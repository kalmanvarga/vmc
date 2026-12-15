!=======================================================================
!  heg_pf_vmc.f90
!
!  Variational Monte Carlo for the 3D homogeneous electron gas (jellium)
!  coupled to a quantized transverse photon field through the
!  Pauli-Fierz Hamiltonian in the VELOCITY (Coulomb) gauge.
!
!      H = sum_i 1/2 [ p_i + A(r_i)/c ]^2  +  V_Ewald(R)
!        + sum_m 1/2 ( p_qm^2 + omega_m^2 q_m^2 )
!
!  Field-coordinate (quadrature) representation: A(r;q) is an ordinary
!  real vector field, so H becomes a magnetic Schroedinger operator on
!  the extended space (R,q) and everything is real-space QMC.
!
!  Trial function
!
!      Psi_T = D_up D_dn exp(-U(R))                     [Slater-Jastrow]
!              * exp(-1/2 sum_m alpha_m q_m^2)          [squeezed vacuum]
!              * exp( (i/c) sum_m q_m Gamma_m(R) )      [entangler]
!
!  KEY STRUCTURAL FACT exploited throughout: the entangler is a PURE
!  PHASE, so |Psi_T|^2 = |D_up D_dn|^2 e^{-2U} * prod_m e^{-alpha_m q_m^2}
!  factorizes exactly.  Therefore
!     - electron sampling is standard jellium VMC (real drift),
!     - photon sampling is an exact, rejection-free Gaussian heat bath,
!     - the entangler affects ONLY the local energy.
!
!  Build:   gfortran -O2 -o heg_pf_vmc heg_pf_vmc.f90
!  Accuracy-upgrade additions in this version:
!    * deterministic Monkhorst-Pack TABC (twist_mode=1),
!    * correlated-sampling ESS diagnostics,
!    * adaptive SR diagonal regularization.
!  See IMPROVEMENTS.tex for the full roadmap and run_replicates.py
!  for independent-seed uncertainty estimation.
!  Run:     ./heg_pf_vmc < input.nml
!
!  Hartree atomic units throughout.
!=======================================================================

!-----------------------------------------------------------------------
module kinds
  implicit none
  integer, parameter :: dp = selected_real_kind(15,307)
end module kinds
!-----------------------------------------------------------------------
module consts
  use kinds
  implicit none
  real(dp), parameter :: pi   = 3.141592653589793238462643_dp
  real(dp), parameter :: twopi= 2.0_dp*pi
  real(dp), parameter :: fourpi = 4.0_dp*pi
  complex(dp), parameter :: iu = (0.0_dp,1.0_dp)
  complex(dp), parameter :: c0 = (0.0_dp,0.0_dp)
  complex(dp), parameter :: c1 = (1.0_dp,0.0_dp)
end module consts

!-----------------------------------------------------------------------
!  Input parameters and derived cell quantities
!-----------------------------------------------------------------------
module params
  use kinds
  use consts
  implicit none

  ! ---- namelist inputs ----
  integer  :: nelec       = 54          ! total electrons (even)
  real(dp) :: rs          = 4.0_dp      ! density parameter
  real(dp) :: cvel        = 137.035999_dp

  character(len=8) :: photon = 'cavity' ! 'none' | 'cavity'
  real(dp) :: omega_c     = 0.5_dp      ! cavity frequency
  integer  :: npol        = 1           ! polarizations (1 or 2)

  !  CAVITY MODEL.  The vector potential is
  !        A(r) = lambda_c * eps * q        (position independent)
  !  so the Hamiltonian is  sum_i (p_i + A)^2/2 + v_ext + H_ph  with
  !        H_ph = (1/2)(p_q^2 + omega_c^2 q^2).
  !  There is NO mode volume and NO dispersion omega = c|k|: a cavity mode's
  !  frequency is fixed by the mirror confinement, not by the in-plane
  !  wavevector, and the coupling strength is an independent parameter.
  !  Consequently c does not appear in the light-matter coupling at all.
  real(dp) :: lambda_c    = 0.1_dp      ! CAVITY COUPLING STRENGTH

  real(dp) :: g_ent       = 0.0_dp      ! entangler amplitude (basis fn 1)
  integer  :: nent        = 1           ! entangler basis size (item 1)
  logical  :: opt_ent     = .true.      ! exact linear solve for the entangler
  ! ---- coherent displacement <A> /= 0  (toroidal magnetic FSE) ----
  logical  :: opt_qbar    = .true.      ! exact solve for the photon displacement
  logical  :: ecs_ref     = .false.     ! also compute the product-state
                                        ! reference E_CS and report
                                        ! E_c,el-ph = E - E_CS
  real(dp) :: alpha_scale = 1.0_dp      ! scale on the analytic alpha_m

  real(dp) :: jas_scale   = 1.0_dp      ! scale on RPA Jastrow amplitude A
  ! ---- ITEM 2: flexible optimized Jastrow ----
  logical  :: opt_jas     = .false.     ! optimize the Jastrow basis coeffs
  integer  :: njas        = 4           ! Jastrow basis size (per spin channel)
  ! ---- ITEM 3: backflow ----
  logical  :: use_bf      = .false.     ! backflow transformation
  integer  :: nbf         = 3           ! backflow basis size
  ! ---- optimizer (stochastic reconfiguration) ----
  integer  :: nopt        = 6           ! SR iterations before production
  integer  :: nopt_blocks = 6           ! blocks per SR iteration
  real(dp) :: sr_step     = 0.6_dp      ! SR step size
  real(dp) :: sr_eps      = 1.0e-3_dp   ! SR regularization
  real(dp) :: sr_maxstep  = 0.03_dp     ! max |parameter change| per iteration.
  logical  :: adaptive_sr  = .true.     ! adapt SR regularization to matrix conditioning
  real(dp) :: sr_eps_min   = 1.0e-5_dp
  real(dp) :: sr_eps_max   = 1.0e-1_dp
                                        ! Jastrow coefficients are O(0.01-0.1),
                                        ! so an uncapped SR direction overshoots
                                        ! badly and the energy just wanders.
  real(dp) :: theta(3)    = 0.0_dp      ! twist angle (units of 2*pi)
  ! ---- external potential: breaks translation symmetry ----
  !  v_ext(r) = -v sum_d cos(2 pi e_d . r / a),  a = L/ncell
  !  For a HOMOGENEOUS gas in a cavity the total momentum is conserved and
  !  the light-matter correlation energy is EXACTLY zero. A lattice
  !  potential is what makes it nonzero (Weber et al. PRL 135, 126901).
  real(dp) :: vext_v      = 0.0_dp      ! potential depth v (0 = homogeneous)
  integer  :: ncell       = 0           ! cells per side; 0 -> nelec^(1/3)
  integer  :: ncut        = 4           ! plane-wave basis: |n|^2 <= ncut^2
  logical  :: do_pt       = .true.      ! also evaluate PT_wtilde (Eq. 4)
  logical  :: use_coulomb = .true.      ! .false. -> non-interacting electrons
                                        ! (lets small systems be checked
                                        !  against exact diagonalization)
  ! ---- photon-dressed orbitals (captures 1p1h (x) 1 photon) ----
  logical  :: opt_kappa   = .false.     ! optimize kappa_ph variationally
  ! ---- ALTERNATIVE ANSATZ: explicit Fock expansion ----
  !  Psi(R,q) = e^{-U(R)} sum_{n=0}^{nfock} c_n G_n(R) chi_n(q)
  !  with chi_n the eigenfunctions of the RENORMALIZED oscillator
  !  wtilde = sqrt(omega_c^2 + N lambda_c^2), and G_n the coefficient of
  !  s^n in det[psi + s rho] (rho = the q-linear orbital response).
  !  n = 0 is the product state; n = 1 reproduces the kappa ansatz.
  !  The photon is integrated ANALYTICALLY (chi_n orthonormal), so there
  !  is no photon sampling noise, and the c_n enter linearly => the
  !  optimum is a generalized eigenvalue problem solved in one shot.
  integer  :: nfock       = -1          ! <0 : off (use the dressed ansatz)
  integer  :: nfock_iter  = 4           ! Rayleigh-Ritz refinement passes
  !  Multi-window response. The n=1 sector is spanned by nwin vectors
  !  G_1^(a), each built from a contiguous energy WINDOW of virtual
  !  orbitals. With nwin=1 the response is locked to the first-order PT
  !  shape and can only be rescaled; several windows let it RESHAPE with
  !  coupling, which is what the strong-coupling regime needs.
  integer  :: nwin        = 1           ! energy windows in the n=1 sector
  !  CORRELATED SAMPLING for the light-matter correlation energy.
  !  |Psi_T|^2 depends on kappa through the determinant, so an E run and a
  !  separate E_CS run follow DIFFERENT walks and their difference carries
  !  sqrt(2) x the full error of each. With corr_ref = .true. the walk is
  !  driven by the kappa = 0 (product) wavefunction and BOTH energies come
  !  from the same configurations:
  !      E_CS = <E_L(0)>,   E = <w E_L(kappa)>/<w>,   w = |det_k/det_0|^2
  !  (the Jastrow and the photon Gaussian are identical and cancel in w).
  !  The difference is then perfectly paired.
  logical  :: corr_ref    = .false.
  real(dp) :: ess_min_ratio = 0.20_dp    ! warn when N_eff / N falls below this
  !  MULTI-KAPPA CORRELATED ESTIMATOR.  The walk is driven by kappa = 0, so
  !  E(kappa) can be evaluated for a whole grid of kappa values on the SAME
  !  configurations at the cost of one extra determinant + local energy per
  !  grid point per measurement.  E_c(kappa) = E(kappa) - E_CS is then fitted
  !  to  b kappa + c kappa^2  (exact through kappa = 0) and reported at its
  !  minimum kappa* = -b/2c.  A fixed, unoptimized kappa_ph underestimates
  !  |E_c| by the factor kappa_ph(2 kappa* - kappa_ph)/kappa*^2 -- 0.36 for
  !  kappa_ph = 0.2 and kappa* = 1.  nkappa = 0 disables the grid.
  integer  :: nkappa      = 0            ! grid points (0 = off; <= 64)
  real(dp) :: kappa_min   = 0.4_dp       ! grid from kappa_min ...
  real(dp) :: kappa_max   = 1.6_dp       ! ... to kappa_max, inclusive
  real(dp) :: kappa_ph    = 0.0_dp      ! amplitude of the q-linear orbital
                                        ! response; kappa=1 reproduces
                                        ! first-order perturbation theory
  integer  :: ntwist      = 1           ! >1 : twist-average (TABC).
  integer  :: twist_mode  = 1           ! 0=random, 1=deterministic Monkhorst-Pack grid
                                        ! single-twist finite-size error is
                                        ! typically 30-80x the statistical
                                        ! error bar, so ntwist=1 gives a
                                        ! precise number that is not accurate.

  integer  :: nequil      = 2000        ! equilibration sweeps
  integer  :: nblocks     = 40
  integer  :: nsteps      = 250         ! measurements per block
  integer  :: ndecorr     = 4           ! sweeps between measurements
  real(dp) :: tau         = -1.0_dp     ! drift-diffusion time step;
                                        ! <0 -> auto default 0.3*rs^2
  logical  :: tune_tau    = .true.      ! auto-tune tau during equilibration
  real(dp) :: acc_target  = 0.57_dp     ! target acceptance (near-optimal:
                                        ! at 0.99+ the error bar is several
                                        ! times larger for the same cost)
  integer  :: seed        = 20260904
  integer  :: ngmax       = 8           ! Ewald reciprocal cutoff (|n|<=ngmax)
  integer  :: nbins_gr    = 100
  logical  :: verbose     = .true.
  logical  :: selftest    = .false.    ! backflow-vs-direct consistency check

  namelist /vmcinput/ nelec, rs, cvel, photon,                             &
       lambda_c, omega_c, npol, ntwist, twist_mode, nent, opt_ent, opt_qbar, ecs_ref,  &
       opt_jas, njas, use_bf, nbf,                                         &
       nopt, nopt_blocks, sr_step, sr_eps, sr_maxstep, adaptive_sr, sr_eps_min, sr_eps_max, &
       g_ent, alpha_scale, jas_scale, theta, vext_v, ncell, ncut, do_pt,   &
       use_coulomb, kappa_ph, opt_kappa, nfock, nfock_iter, nwin, corr_ref, ess_min_ratio, &
       nkappa, kappa_min, kappa_max,                                        &
       nequil,                                                             &
       nblocks,                                                            &
       nsteps, ndecorr, tau, tune_tau, acc_target, seed, ngmax,          &
       nbins_gr, verbose, selftest

  ! ---- derived ----
  integer  :: nup, ndn
  real(dp) :: boxl, omega_v, dens, kfermi, wplasma, rcut

contains

  subroutine read_input()
    implicit none
    integer :: ios
    read(*,nml=vmcinput,iostat=ios)
    if (ios /= 0) then
       write(*,'(a)') '# no/!bad namelist on stdin -- using defaults'
    end if
    if (mod(nelec,2) /= 0) then
       write(*,'(a)') '# ERROR: nelec must be even (unpolarized gas)'
       stop 1
    end if
    nup = nelec/2
    ndn = nelec/2

    dens    = 3.0_dp/(fourpi*rs**3)
    omega_v = real(nelec,dp)/dens
    boxl    = omega_v**(1.0_dp/3.0_dp)
    rcut    = 0.5_dp*boxl
    kfermi  = (3.0_dp*pi*pi*dens)**(1.0_dp/3.0_dp)
    wplasma = sqrt(fourpi*dens)
    if (tau <= 0.0_dp) tau = min(0.5_dp,0.03_dp*rs**2)
    if (vext_v /= 0.0_dp) then
       if (ncell <= 0) then
          ncell = nint(real(nelec,dp)**(1.0_dp/3.0_dp))
          if (ncell**3 /= nelec) ncell = 1
       end if
       if (ncell < 1) ncell = 1
    end if
  end subroutine read_input

  !--- minimum image of a displacement vector -------------------------
  pure subroutine min_image(s)
    real(dp), intent(inout) :: s(3)
    integer :: k
    do k = 1, 3
       s(k) = s(k) - boxl*anint(s(k)/boxl)
    end do
  end subroutine min_image

end module params

!-----------------------------------------------------------------------
!  Random numbers: xorshift + Box-Muller
!-----------------------------------------------------------------------
module rng
  use kinds
  implicit none
  integer(kind=8), private :: state = 88172645463325252_8
  logical,  private :: have_spare = .false.
  real(dp), private :: spare = 0.0_dp
contains
  subroutine rng_seed(s)
    integer, intent(in) :: s
    state = int(s,8)*2862933555777941757_8 + 3037000493_8
    if (state == 0_8) state = 88172645463325252_8
    have_spare = .false.
  end subroutine rng_seed

  function urand() result(u)
    real(dp) :: u
    state = ieor(state, ishft(state, 13))
    state = ieor(state, ishft(state,-7))
    state = ieor(state, ishft(state, 17))
    u = real(iand(state, 4503599627370495_8),dp)/4503599627370496.0_dp
    if (u <= 0.0_dp) u = 1.0e-16_dp
  end function urand

  function grand() result(g)
    real(dp) :: g, u1, u2, r
    if (have_spare) then
       g = spare ; have_spare = .false. ; return
    end if
    do
       u1 = 2.0_dp*urand() - 1.0_dp
       u2 = 2.0_dp*urand() - 1.0_dp
       r  = u1*u1 + u2*u2
       if (r > 0.0_dp .and. r < 1.0_dp) exit
    end do
    r = sqrt(-2.0_dp*log(r)/r)
    g = u1*r ; spare = u2*r ; have_spare = .true.
  end function grand
end module rng

!-----------------------------------------------------------------------
!  Ewald sum for jellium (electrons + rigid neutralizing background)
!
!  V(R) = sum_{i<j} v_E(r_ij) + (N/2) v_M
!
!  Reciprocal part evaluated through the structure factor -> O(N*NG).
!-----------------------------------------------------------------------
module ewald_mod
  use kinds ; use consts ; use params
  implicit none
  integer :: nvec_g = 0
  real(dp), allocatable :: gvec(:,:), gfac(:)   ! gfac = exp(-G^2/4k^2)/G^2
  real(dp) :: kappa, vmad, const_pair
contains

  subroutine ewald_init()
    integer :: n1,n2,n3,ng
    real(dp) :: g(3), g2, ssum, r
    integer :: l1,l2,l3

    kappa = 7.0_dp/boxl        ! erfc(kappa*L/2)=erfc(3.5) ~ 7e-7

    ! --- reciprocal vectors ---
    ng = 0
    do n1 = -ngmax, ngmax ; do n2 = -ngmax, ngmax ; do n3 = -ngmax, ngmax
       if (n1==0 .and. n2==0 .and. n3==0) cycle
       if (n1*n1+n2*n2+n3*n3 > ngmax*ngmax) cycle
       ng = ng + 1
    end do ; end do ; end do
    nvec_g = ng
    allocate(gvec(3,ng), gfac(ng))
    ng = 0
    do n1 = -ngmax, ngmax ; do n2 = -ngmax, ngmax ; do n3 = -ngmax, ngmax
       if (n1==0 .and. n2==0 .and. n3==0) cycle
       if (n1*n1+n2*n2+n3*n3 > ngmax*ngmax) cycle
       ng = ng + 1
       g = twopi/boxl*[real(n1,dp),real(n2,dp),real(n3,dp)]
       g2 = dot_product(g,g)
       gvec(:,ng) = g
       gfac(ng)   = exp(-g2/(4.0_dp*kappa**2))/g2
    end do ; end do ; end do

    ! constant appearing once per pair
    const_pair = -pi/(kappa**2*omega_v)

    ! --- Madelung constant ---
    ! v_M = -pi/(k^2 V) - 2k/sqrt(pi)
    !       + sum_{L/=0} erfc(k|L|)/|L| + (4pi/V) sum_G exp(-G^2/4k^2)/G^2
    ssum = 0.0_dp
    do l1 = -2,2 ; do l2 = -2,2 ; do l3 = -2,2
       if (l1==0 .and. l2==0 .and. l3==0) cycle
       r = boxl*sqrt(real(l1*l1+l2*l2+l3*l3,dp))
       ssum = ssum + erfc(kappa*r)/r
    end do ; end do ; end do
    vmad = const_pair - 2.0_dp*kappa/sqrt(pi) + ssum                       &
         + (fourpi/omega_v)*sum(gfac)
  end subroutine ewald_init

  !--- total potential energy for configuration R ---------------------
  function ewald_energy(r) result(v)
    real(dp), intent(in) :: r(3,nelec)
    real(dp) :: v, s(3), rr, gr, vre, vrec
    complex(dp) :: rho
    integer :: i,j,ig

    v = 0.0_dp
    if (.not. use_coulomb) return

    ! real space (minimum image only; erfc kills the rest)
    vre = 0.0_dp
    do i = 1, nelec-1
       do j = i+1, nelec
          s = r(:,i) - r(:,j)
          call min_image(s)
          rr = sqrt(dot_product(s,s))
          vre = vre + erfc(kappa*rr)/rr
       end do
    end do

    ! reciprocal space via structure factor
    vrec = 0.0_dp
    do ig = 1, nvec_g
       rho = c0
       do i = 1, nelec
          gr = dot_product(gvec(:,ig), r(:,i))
          rho = rho + cmplx(cos(gr), sin(gr), dp)
       end do
       vrec = vrec + gfac(ig)*(real(rho*conjg(rho),dp) - real(nelec,dp))
    end do
    vrec = (twopi/omega_v)*vrec

    v = vre + vrec                                                          &
      + const_pair*0.5_dp*real(nelec,dp)*real(nelec-1,dp)                   &
      + 0.5_dp*real(nelec,dp)*vmad
  end function ewald_energy

end module ewald_mod

!-----------------------------------------------------------------------
!  Plane-wave orbitals: closed-shell filling with optional twist
!-----------------------------------------------------------------------
module orbitals_mod
  use kinds ; use consts ; use params
  implicit none
  real(dp), allocatable :: korb(:,:), k2orb(:)
  integer :: norb
  ! ---- general (v_ext /= 0) orbitals: eigenvectors in a plane-wave basis --
  logical :: vext_on = .false.
  integer :: nbasis = 0
  integer,  allocatable :: nbas(:,:)      ! integer plane-wave labels
  real(dp), allocatable :: kbas(:,:), k2bas(:)
  complex(dp), allocatable :: corb(:,:)   ! (nbasis,nbasis) eigenvectors
  !  Photon-dressed orbitals.  The cavity perturbation lambda_c q (eps.p)
  !  promotes an electron from an occupied state n to an empty state m
  !  while creating one photon; a single determinant times a Gaussian
  !  times a PHASE cannot represent that.  Making the orbitals depend on
  !  the photon coordinate can:
  !     phi_n(r;q) = psi_n(r) + kappa*q * sum_{m unocc} d_nm psi_m(r),
  !     d_nm = -lambda_c <m|eps.p|n> / (wtilde + e_m - e_n),
  !  which is exactly the first-order perturbed state at kappa = 1.
  !  Stored as coefficient vectors so orb_gen just uses c + kappa*q*resp.
  complex(dp), allocatable :: resp(:,:,:) ! (nbasis,norb,nwin)
  integer :: iwin_cur = 1                 ! active window
  !  Second-order response. det[psi + s rho1] can only produce k
  !  SIMULTANEOUS single excitations of DIFFERENT orbitals -- it can never
  !  promote one orbital twice, so the process "one electron absorbs two
  !  photons" is absent from the ansatz entirely. Adding an s^2 term,
  !      psi -> psi + s rho1 + s^2 rho2,
  !  puts the doubly-promoted orbital into the determinant.
  complex(dp), allocatable :: resp2(:,:)  ! (nbasis,norb)
  !  SPARSITY. v_ext couples n -> n +- ncell*e_d only, so each orbital is a
  !  combination of a few plane waves even when the basis is large, and the
  !  amplitudes fall off fast with the number of coupling steps. Evaluating
  !  orbitals as a dense O(nbasis) sum is what made ncut = 9 (nbasis 3071)
  !  unrunnable: cost per electron ~ nbasis*norb ~ M^6, total ~ M^9.
  integer,  allocatable :: nspar(:), ispar(:,:)
  logical :: use_r2 = .false.
  real(dp) :: qcur = 0.0_dp               ! current photon coordinate
  real(dp), allocatable :: eall(:)        ! all eigenvalues
  !  COSET (BLOCK) STRUCTURE.  v_ext couples n -> n +- ncell*e_d and nothing
  !  else, so the one-body Hamiltonian is block diagonal over the ncell^3
  !  residue classes of n mod ncell: h(i,j) = 0 unless
  !  nbas(:,i) == nbas(:,j)  (mod ncell).  Diagonalizing the blocks instead
  !  of the full matrix turns an O(nbasis^3) zheev into ncell^3 solves of
  !  size nbasis/ncell^3, a saving of ~ncell^6 (~4000x at ncell = 4).
  !  The same structure makes <m|eps.p|n> vanish unless m and n share a
  !  coset (eps.p is diagonal in the plane-wave basis), which is used by
  !  pt_energy, build_response, build_response2 and density_q2.
  integer :: ncos = 0                     ! number of occupied cosets
  integer,  allocatable :: cos_nb(:)      ! plane waves in each coset
  integer,  allocatable :: cos_bas(:,:)   ! (max size, ncos) basis indices
  integer,  allocatable :: bas_cos(:)     ! coset of each basis function
  integer,  allocatable :: orb_cos(:)     ! coset of each orbital (eigenvector)
contains

  !-------------------------------------------------------------------
  !  Build and diagonalize the one-body Hamiltonian
  !      h = p^2/2 + v_ext(r),   v_ext = -v sum_d cos(2 pi e_d . r / a)
  !  in the plane-wave basis {k_n = 2pi(n+theta)/L}.  The cosine couples
  !  n to n +- ncell*e_d with matrix element -v/2, so h is sparse and
  !  Hermitian.  Its lowest eigenvectors replace the plane waves as
  !  orbitals; at v = 0 they collapse back to single plane waves.
  !-------------------------------------------------------------------
  subroutine orbitals_vext_init()
    integer :: n1,n2,n3,i,j,d,nb,info,lwork
    real(dp) :: kv(3), cmx
    complex(dp), allocatable :: h(:,:), work(:), vall(:,:)
    real(dp), allocatable :: rwork(:), eb(:), evtmp(:)
    integer,  allocatable :: tag_ic(:), iord(:)
    integer :: dn(3), ic, ia, ib, nbb, mxb, nfill, imn, itmp

    nb = ncut
    nbasis = 0
    do n1=-nb,nb ; do n2=-nb,nb ; do n3=-nb,nb
       if (n1*n1+n2*n2+n3*n3 <= ncut*ncut) nbasis = nbasis + 1
    end do ; end do ; end do
    if (allocated(nbas)) deallocate(nbas,kbas,k2bas,corb,eall)
    allocate(nbas(3,nbasis), kbas(3,nbasis), k2bas(nbasis))
    allocate(corb(nbasis,nbasis), eall(nbasis))
    i = 0
    do n1=-nb,nb ; do n2=-nb,nb ; do n3=-nb,nb
       if (n1*n1+n2*n2+n3*n3 > ncut*ncut) cycle
       i = i + 1
       nbas(:,i) = [n1,n2,n3]
       kv = (twopi*[real(n1,dp),real(n2,dp),real(n3,dp)] + twopi*theta)/boxl
       kbas(:,i) = kv ; k2bas(i) = dot_product(kv,kv)
    end do ; end do ; end do

    !  ---- block-diagonal solve over the cosets of n mod ncell ----
    !  Equivalent to one dense zheev on the full nbasis x nbasis matrix, but
    !  ~ncell^6 cheaper.  ASSUMPTION: the only off-diagonal coupling is the
    !  one built below, n -> n +- ncell*e_d, which preserves n mod ncell.
    !  If v_ext is ever generalized (anisotropic periods, extra harmonics,
    !  a non-separable potential) this decomposition must be revisited --
    !  build_cosets would have to group by whatever subgroup h preserves.
    call build_cosets()

    mxb = 0
    do ic = 1, ncos ; mxb = max(mxb, cos_nb(ic)) ; end do
    allocate(evtmp(nbasis), tag_ic(nbasis))
    allocate(vall(mxb,nbasis))
    vall = c0
    lwork = max(4*mxb, 1)
    allocate(work(lwork), rwork(max(3*mxb,1)))
    nfill = 0
    do ic = 1, ncos
       nbb = cos_nb(ic)
       allocate(h(nbb,nbb))
       h = c0
       do ia = 1, nbb
          i = cos_bas(ia,ic)
          h(ia,ia) = cmplx(0.5_dp*k2bas(i), 0.0_dp, dp)
          do ib = 1, nbb
             if (ia == ib) cycle
             j = cos_bas(ib,ic)
             dn = nbas(:,i) - nbas(:,j)
             do d = 1, 3
                if (abs(dn(d)) == ncell .and. sum(abs(dn)) == ncell) then
                   h(ia,ib) = h(ia,ib) - cmplx(0.5_dp*vext_v, 0.0_dp, dp)
                end if
             end do
          end do
       end do
       allocate(eb(nbb))
       call zheev('V','U', nbb, h, nbb, eb, work, lwork, rwork, info)
       if (info /= 0) then
          write(*,'(a,i0,a,i0)') '# ERROR: zheev failed on coset ', ic,       &
               ', info = ', info
          stop 1
       end if
       do ia = 1, nbb
          nfill = nfill + 1
          evtmp(nfill)  = eb(ia)
          tag_ic(nfill) = ic
          vall(1:nbb,nfill) = h(1:nbb,ia)
       end do
       deallocate(h, eb)
    end do
    deallocate(work, rwork)
    if (nfill /= nbasis) then
       write(*,'(a)') '# ERROR: coset decomposition lost basis functions'
       stop 1
    end if

    !  global ascending sort of the block eigenvalues (selection sort: ties
    !  break on (coset, local index), so the ordering is deterministic)
    if (allocated(orb_cos)) deallocate(orb_cos)
    allocate(orb_cos(nbasis))
    allocate(iord(nbasis))
    do i = 1, nbasis ; iord(i) = i ; end do
    do i = 1, nbasis
       imn = i
       do j = i+1, nbasis
          if (evtmp(iord(j)) < evtmp(iord(imn))) imn = j
       end do
       itmp = iord(i) ; iord(i) = iord(imn) ; iord(imn) = itmp
    end do

    corb = c0
    do i = 1, nbasis
       j  = iord(i)
       ic = tag_ic(j)
       eall(i)    = evtmp(j)
       orb_cos(i) = ic
       do ia = 1, cos_nb(ic)
          corb(cos_bas(ia,ic), i) = vall(ia,j)
       end do
    end do
    deallocate(evtmp, tag_ic, vall, iord)

    !  response vectors (single polarization along peps(:,1) is assumed;
    !  guarded in the driver)
    if (allocated(resp)) deallocate(resp)
    allocate(resp(nbasis,norb,max(nwin,1))) ; resp = c0
    if (allocated(resp2)) deallocate(resp2)
    allocate(resp2(nbasis,norb)) ; resp2 = c0

    if (norb > nbasis) then
       write(*,'(a)') '# ERROR: basis smaller than the number of orbitals'
       stop 1
    end if
    if (ncut < 2*ncell) then
       write(*,'(a)') '# ***************************************************'
       write(*,'(a,i0,a,i0,a)') '# WARNING: ncut = ', ncut,                  &
            ' is too small for ncell = ', ncell, '.'
       write(*,'(a)') '#   v_ext couples n -> n +- ncell*e_d, so a basis'
       write(*,'(a)') '#   with |n| < 2*ncell captures at most one coupling'
       write(*,'(a)') '#   shell and the energy is far from converged.'
       write(*,'(a,i0,a)') '#   Use ncut >= ', 3*ncell, ' and check.'
       write(*,'(a)') '# ***************************************************'
    end if
    !  build the sparse index list (threshold on |c|^2 relative to the max)
    if (allocated(nspar)) deallocate(nspar, ispar)
    allocate(nspar(norb), ispar(nbasis,norb))
    nspar = 0
    do i = 1, norb
       cmx = 0.0_dp
       do j = 1, nbasis
          cmx = max(cmx, real(corb(j,i)*conjg(corb(j,i)),dp))
       end do
       do j = 1, nbasis
          if (real(corb(j,i)*conjg(corb(j,i)),dp) > 1.0e-12_dp*cmx) then
             nspar(i) = nspar(i) + 1
             ispar(nspar(i),i) = j
          end if
       end do
    end do
    if (verbose .and. all(theta == 0.0_dp))                                 &
         write(*,'(a,f8.1,a,i0,a)') '# orbital sparsity: ',                 &
         real(sum(nspar),dp)/norb, ' of ', nbasis, ' plane waves per orbital'

    if (verbose .and. all(theta == 0.0_dp)) then
       write(*,'(a)')      '# --- external potential ------------------'
       write(*,'(a,f12.6)')'# v_ext depth v          : ', vext_v
       write(*,'(a,i0)')   '# cells per side         : ', ncell
       write(*,'(a,f12.6)')'# lattice constant a     : ', boxl/ncell
       write(*,'(a,i0)')   '# plane-wave basis size  : ', nbasis
       write(*,'(a,2f12.6)')'# lowest / HOMO energy  : ', eall(1), eall(norb)
       write(*,'(a,f12.6)')'# gap to next state      : ',                    &
            eall(norb+1)-eall(norb)
       write(*,'(a)')      '# -----------------------------------------'
    end if
  end subroutine orbitals_vext_init

  !-------------------------------------------------------------------
  !  Partition the plane-wave basis into the residue classes of n mod ncell.
  !  h connects n only to n +- ncell*e_d, which preserves n mod ncell, so
  !  each class is an invariant subspace.  Empty classes are dropped, so
  !  ncos <= ncell^3 and the routine is safe for any ncell (ncell = 1 gives
  !  a single class and reproduces the dense solve).
  !-------------------------------------------------------------------
  subroutine build_cosets()
    integer :: i, lab, mx, ncell3
    integer, allocatable :: cnt(:), map(:)
    integer :: r(3)
    ncell3 = ncell**3
    allocate(cnt(0:ncell3-1), map(0:ncell3-1))
    cnt = 0
    if (allocated(bas_cos)) deallocate(bas_cos)
    allocate(bas_cos(nbasis))
    do i = 1, nbasis
       r = modulo(nbas(:,i), ncell)          ! modulo, not mod: r >= 0
       lab = (r(1)*ncell + r(2))*ncell + r(3)
       bas_cos(i) = lab
       cnt(lab) = cnt(lab) + 1
    end do
    ncos = 0 ; map = 0
    do lab = 0, ncell3-1
       if (cnt(lab) > 0) then
          ncos = ncos + 1 ; map(lab) = ncos
       end if
    end do
    mx = maxval(cnt)
    if (allocated(cos_nb)) deallocate(cos_nb, cos_bas)
    allocate(cos_nb(ncos), cos_bas(mx,ncos))
    cos_nb = 0
    do i = 1, nbasis
       lab = map(bas_cos(i))
       bas_cos(i) = lab                       ! re-label 1..ncos
       cos_nb(lab) = cos_nb(lab) + 1
       cos_bas(cos_nb(lab), lab) = i
    end do
    deallocate(cnt, map)
  end subroutine build_cosets

  !--- build the q-linear orbital response (needs the cavity parameters)
  !  Response vectors, partitioned into nwin contiguous energy windows of
  !  the (energy-ordered) virtual space. Window a collects virtuals
  !  m in [norb + 1 + (a-1)*nv/nwin , norb + a*nv/nwin].
  subroutine build_response(epsv, lam, wt)
    real(dp), intent(in) :: epsv(3), lam, wt
    integer :: n_, m_, g_, ia, nv, m1, m2, ic, gs_
    complex(dp) :: mel
    real(dp) :: dE
    resp = c0
    if (.not. vext_on) return
    nv = nbasis - norb
    do ia = 1, nwin
       m1 = norb + 1 + ((ia-1)*nv)/nwin
       m2 = norb + (ia*nv)/nwin
       do n_ = 1, norb
          ic = orb_cos(n_)
          do m_ = m1, m2
             !  eps.p is diagonal in the plane-wave basis, so <m|eps.p|n>
             !  vanishes unless m and n live in the same coset; the g sum
             !  then runs over that coset only.
             if (orb_cos(m_) /= ic) cycle
             mel = c0
             do gs_ = 1, cos_nb(ic)
                g_ = cos_bas(gs_,ic)
                mel = mel + conjg(corb(g_,m_))                              &
                     *cmplx(dot_product(epsv, kbas(:,g_)),0.0_dp,dp)        &
                     *corb(g_,n_)
             end do
             dE = eall(m_) - eall(n_)
             do gs_ = 1, cos_nb(ic)
                g_ = cos_bas(gs_,ic)
                resp(g_,n_,ia) = resp(g_,n_,ia)                             &
                     - lam*mel/(wt+dE)*corb(g_,m_)
             end do
          end do
       end do
    end do
  end subroutine build_response

  !  rho2_n = sum_{m'} |m'> sum_m <m'|eps.p|m><m|eps.p|n>
  !           / [ (2 wt + e_m' - e_n)(wt + e_m - e_n) ]
  !  Overall sign and scale are absorbed by the variational coefficient,
  !  so only the SHAPE matters here.
  subroutine build_response2(epsv, lam, wt)
    real(dp), intent(in) :: epsv(3), lam, wt
    integer :: n_, m_, mp, g_, ic, gs_
    complex(dp) :: mel1, mel2, amp
    resp2 = c0
    if (.not. use_r2 .or. .not. vext_on) return
    do n_ = 1, norb
       ic = orb_cos(n_)                      ! both eps.p steps stay in-coset
       do mp = norb+1, nbasis
          if (orb_cos(mp) /= ic) cycle
          amp = c0
          do m_ = norb+1, nbasis
             if (orb_cos(m_) /= ic) cycle
             mel1 = c0 ; mel2 = c0
             do gs_ = 1, cos_nb(ic)
                g_ = cos_bas(gs_,ic)
                mel1 = mel1 + conjg(corb(g_,m_))                            &
                     *cmplx(dot_product(epsv,kbas(:,g_)),0.0_dp,dp)*corb(g_,n_)
                mel2 = mel2 + conjg(corb(g_,mp))                            &
                     *cmplx(dot_product(epsv,kbas(:,g_)),0.0_dp,dp)*corb(g_,m_)
             end do
             amp = amp + mel2*mel1                                          &
                  /cmplx((2.0_dp*wt+eall(mp)-eall(n_))                      &
                        *(wt+eall(m_)-eall(n_)),0.0_dp,dp)
          end do
          do gs_ = 1, cos_nb(ic)
             g_ = cos_bas(gs_,ic)
             resp2(g_,n_) = resp2(g_,n_) + lam**2*amp*corb(g_,mp)
          end do
       end do
    end do
  end subroutine build_response2

  !--- general orbital evaluation: phi, grad phi, lap phi -------------
  subroutine orb_gen(r, ns, phi, dphi, d2phi)
    real(dp), intent(in)  :: r(3)
    integer,  intent(in)  :: ns
    complex(dp), intent(out) :: phi(ns), dphi(3,ns), d2phi(ns)
    integer :: g, j, gs_
    real(dp) :: kr
    complex(dp) :: ph(nbasis), w
    do g = 1, nbasis
       kr = dot_product(kbas(:,g), r)
       ph(g) = cmplx(cos(kr), sin(kr), dp)
    end do
    phi = c0 ; dphi = c0 ; d2phi = c0
    do j = 1, ns
       do gs_ = 1, nspar(j)
          g = ispar(gs_,j)
          w = (corb(g,j) + kappa_ph*qcur*resp(g,j,iwin_cur))*ph(g)
          if (use_r2) w = w + kappa_ph*qcur*qcur*resp2(g,j)*ph(g)
          phi(j)    = phi(j)    + w
          dphi(:,j) = dphi(:,j) + iu*kbas(:,g)*w
          d2phi(j)  = d2phi(j)  - k2bas(g)*w
       end do
    end do
  end subroutine orb_gen

  !--- phi, grad phi and the full 3x3 HESSIAN, for backflow with v_ext ---
  subroutine orb_hess(r, ns, phi, dphi, hess)
    real(dp), intent(in)  :: r(3)
    integer,  intent(in)  :: ns
    complex(dp), intent(out) :: phi(ns), dphi(3,ns), hess(3,3,ns)
    integer :: g, j, a, b
    real(dp) :: kr
    complex(dp) :: ph(nbasis), w
    do g = 1, nbasis
       kr = dot_product(kbas(:,g), r)
       ph(g) = cmplx(cos(kr), sin(kr), dp)
    end do
    phi = c0 ; dphi = c0 ; hess = c0
    do j = 1, ns
       do g = 1, nbasis
          w = (corb(g,j) + kappa_ph*qcur*resp(g,j,iwin_cur))*ph(g)
          if (use_r2) w = w + kappa_ph*qcur*qcur*resp2(g,j)*ph(g)
          phi(j) = phi(j) + w
          dphi(:,j) = dphi(:,j) + iu*kbas(:,g)*w
          do a = 1, 3
             do b = 1, 3
                hess(a,b,j) = hess(a,b,j) - kbas(a,g)*kbas(b,g)*w
             end do
          end do
       end do
    end do
  end subroutine orb_hess

  !--- d phi_j / dq at r (the q-derivative of the dressed orbital) -----
  subroutine orb_dq(r, ns, dphidq)
    real(dp), intent(in)  :: r(3)
    integer,  intent(in)  :: ns
    complex(dp), intent(out) :: dphidq(ns)
    integer :: g, j
    real(dp) :: kr
    complex(dp) :: ph(nbasis)
    dphidq = c0
    if (.not. vext_on) return
    do g = 1, nbasis
       kr = dot_product(kbas(:,g), r)
       ph(g) = cmplx(cos(kr), sin(kr), dp)
    end do
    do j = 1, ns
       do g = 1, nbasis
          dphidq(j) = dphidq(j) + resp(g,j,iwin_cur)*ph(g)  ! kappa by caller
          if (use_r2) dphidq(j) = dphidq(j)                                 &
               + 2.0_dp*qcur*resp2(g,j)*ph(g)
       end do
    end do
  end subroutine orb_dq

  !--- Q^2 = int |eps.grad n|^2 / int n^2  -- EXACTLY, from the orbitals ---
  !
  !  Weber et al. Eq. (5) parameterizes the light-matter correlation energy
  !  through this density-gradient measure. Because the orbitals are known
  !  as plane-wave expansions, n(r) has exact Fourier components
  !      n_K = 2 sum_j sum_{G-G'=K} conj(c_G'j) c_Gj
  !  and then Q^2 = sum_K |eps.K|^2 |n_K|^2 / sum_K |n_K|^2 -- no sampling.
  subroutine density_q2(epsv, q2)
    real(dp), intent(in)  :: epsv(3)
    real(dp), intent(out) :: q2
    integer :: j, g1, g2, dn(3), ix, nb2, i1,i2,i3, ic, gs1, gs2
    complex(dp), allocatable :: nk(:,:,:)
    real(dp) :: num, den, kv(3)
    q2 = 0.0_dp
    if (.not. vext_on) return
    nb2 = 2*ncut
    allocate(nk(-nb2:nb2,-nb2:nb2,-nb2:nb2))
    nk = c0
    !  orbital j has support only on its own coset, so both plane-wave sums
    !  run over that coset instead of the whole basis (ncell^6 fewer terms)
    do j = 1, norb
       ic = orb_cos(j)
       do gs1 = 1, cos_nb(ic)
          g1 = cos_bas(gs1,ic)
          do gs2 = 1, cos_nb(ic)
             g2 = cos_bas(gs2,ic)
             dn = nbas(:,g1) - nbas(:,g2)
             if (maxval(abs(dn)) > nb2) cycle
             nk(dn(1),dn(2),dn(3)) = nk(dn(1),dn(2),dn(3))                  &
                  + 2.0_dp*conjg(corb(g2,j))*corb(g1,j)
          end do
       end do
    end do
    num = 0.0_dp ; den = 0.0_dp
    do i1 = -nb2, nb2 ; do i2 = -nb2, nb2 ; do i3 = -nb2, nb2
       kv = twopi*[real(i1,dp),real(i2,dp),real(i3,dp)]/boxl
       den = den + real(nk(i1,i2,i3)*conjg(nk(i1,i2,i3)),dp)
       num = num + dot_product(epsv,kv)**2                                  &
             *real(nk(i1,i2,i3)*conjg(nk(i1,i2,i3)),dp)
    end do ; end do ; end do
    if (den > 0.0_dp) q2 = num/den
    deallocate(nk)
    ix = 0
  end subroutine density_q2

  !--- the external potential itself ----------------------------------
  pure function vext_of(r) result(v)
    real(dp), intent(in) :: r(3)
    real(dp) :: v, g
    integer :: d
    v = 0.0_dp
    if (.not. vext_on) return
    g = twopi*real(ncell,dp)/boxl
    do d = 1, 3
       v = v - vext_v*cos(g*r(d))
    end do
  end function vext_of

  subroutine orbitals_init()
    integer :: nb, n1,n2,n3, ntot, i, j, imin
    real(dp), allocatable :: kk(:,:), k2(:)
    real(dp) :: kv(3), tmp(3), t2, degtol
    integer,  allocatable :: idx(:)
    integer :: itmp

    nb = 6
    ntot = (2*nb+1)**3
    allocate(kk(3,ntot), k2(ntot), idx(ntot))
    i = 0
    do n1 = -nb, nb ; do n2 = -nb, nb ; do n3 = -nb, nb
       i = i + 1
       kv = (twopi*[real(n1,dp),real(n2,dp),real(n3,dp)] + twopi*theta)/boxl
       kk(:,i) = kv
       k2(i)   = dot_product(kv,kv)
       idx(i)  = i
    end do ; end do ; end do

    ! selection sort on the lowest nup entries
    norb = max(nup,ndn)
    do i = 1, norb
       imin = i
       do j = i+1, ntot
          if (k2(idx(j)) < k2(idx(imin))) imin = j
       end do
       itmp = idx(i) ; idx(i) = idx(imin) ; idx(imin) = itmp
    end do

    if (allocated(korb))   deallocate(korb)
    if (allocated(k2orb))  deallocate(k2orb)
    allocate(korb(3,norb), k2orb(norb))
    do i = 1, norb
       korb(:,i) = kk(:,idx(i))
       k2orb(i)  = k2(idx(i))
    end do

    ! open-shell warning
    degtol = 1.0e-8_dp*max(1.0_dp,k2orb(norb))
    imin = 0
    do j = norb+1, ntot
       if (abs(k2(idx(j)) - k2orb(norb)) < degtol) imin = imin + 1
    end do
    ! (idx beyond norb is unsorted; do an explicit scan instead)
    imin = 0
    do j = 1, ntot
       if (abs(k2(j) - k2orb(norb)) < degtol) imin = imin + 1
    end do
    if (imin > 1 .and. all(theta == 0.0_dp)) then
       ! count how many of those are already occupied
       itmp = 0
       do i = 1, norb
          if (abs(k2orb(i) - k2orb(norb)) < degtol) itmp = itmp + 1
       end do
       if (itmp /= imin) write(*,'(a,i0,a)')                                &
            '# WARNING: open shell at the Fermi level (deg=',imin,          &
            ') -- use a magic N or a nonzero twist'
    end if

    ! total momentum check
    tmp = 0.0_dp
    do i = 1, nup ; tmp = tmp + korb(:,i) ; end do
    do i = 1, ndn ; tmp = tmp + korb(:,i) ; end do
    t2 = sqrt(dot_product(tmp,tmp))
    if (verbose .and. all(theta == 0.0_dp))                                 &
         write(*,'(a,es12.4)') '# |total canonical momentum| = ', t2

    deallocate(kk,k2,idx)
    vext_on = (vext_v /= 0.0_dp)
    if (vext_on) call orbitals_vext_init()
  end subroutine orbitals_init

end module orbitals_mod

!-----------------------------------------------------------------------
!  RPA/Ceperley Jastrow, truncated smoothly at rc = L/2 with the cusp
!  restored by re-solving for F.
!
!      u(r) = (A/r)(1 - exp(-r/F)),   Psi ~ exp(-sum_{i<j} u)
!      truncated:  ut(r) = u(r) - u(rc) - (r-rc) u'(rc)
!      cusp:       ut'(0) = -1/2 (unlike),  -1/4 (like)
!-----------------------------------------------------------------------
module jastrow_mod
  use kinds ; use consts ; use params
  implicit none
  real(dp) :: ajas, fpar, fanti, ushift_p, uslope_p, ushift_a, uslope_a
  real(dp), allocatable :: cjas(:,:)    ! (njas,2): 1=like spins, 2=unlike
contains

  pure function u_raw(r,a,f) result(y)
    real(dp), intent(in) :: r,a,f
    real(dp) :: y
    y = (a/r)*(1.0_dp - exp(-r/f))
  end function u_raw

  pure function du_raw(r,a,f) result(y)
    real(dp), intent(in) :: r,a,f
    real(dp) :: y, e
    e = exp(-r/f)
    y = -(a/r**2)*(1.0_dp-e) + (a/(r*f))*e
  end function du_raw

  pure function d2u_raw(r,a,f) result(y)
    real(dp), intent(in) :: r,a,f
    real(dp) :: y, e
    e = exp(-r/f)
    y = (2.0_dp*a/r**3)*(1.0_dp-e) - (2.0_dp*a/(r**2*f))*e - (a/(r*f**2))*e
  end function d2u_raw

  ! residual: ut'(0) + cusp = 0 ,  ut'(0) = -A/(2F^2) - u'(rc)
  pure function cusp_res(f,a,cusp) result(res)
    real(dp), intent(in) :: f,a,cusp
    real(dp) :: res
    res = -a/(2.0_dp*f*f) - du_raw(rcut,a,f) + cusp
  end function cusp_res

  subroutine solve_f(a, cusp, f)
    real(dp), intent(in)  :: a, cusp
    real(dp), intent(out) :: f
    real(dp) :: lo, hi, mid, flo, fmid
    integer  :: it
    lo = 1.0e-3_dp ; hi = 50.0_dp
    flo = cusp_res(lo,a,cusp)
    do it = 1, 200
       mid  = 0.5_dp*(lo+hi)
       fmid = cusp_res(mid,a,cusp)
       if (flo*fmid <= 0.0_dp) then
          hi = mid
       else
          lo = mid ; flo = fmid
       end if
    end do
    f = 0.5_dp*(lo+hi)
  end subroutine solve_f

  !  Jastrow basis:  T_p(r) = (1-x)^3 x^(p+1),  x = r/rc,  p = 1..njas
  !  T_p(0)=T_p'(0)=0 so the Kato cusp of the RPA part is untouched, and
  !  T_p(rc)=T_p'(rc)=0 so the cutoff stays smooth.  Optimizing these
  !  coefficients turns a 1-parameter 1978-era Jastrow into a flexible one.
  pure subroutine jas_basis(r, ip, t, dt, d2t)
    real(dp), intent(in)  :: r
    integer,  intent(in)  :: ip
    real(dp), intent(out) :: t, dt, d2t
    real(dp) :: x, om, pn
    if (r >= rcut) then
       t = 0.0_dp ; dt = 0.0_dp ; d2t = 0.0_dp ; return
    end if
    x = r/rcut ; om = 1.0_dp - x
    if (ip == 1) then
       ! (1-x)^3 (1+3x): the ONLY member with T(0)/=0. Without it the basis
       ! cannot adjust the overall magnitude of u at short/medium range, so
       ! a mis-scaled RPA amplitude is unreachable. T'(0)=0 keeps the cusp.
       t   =  om**3*(1.0_dp+3.0_dp*x)
       dt  = -12.0_dp*x*om**2/rcut
       d2t = -12.0_dp*om*(1.0_dp-3.0_dp*x)/rcut**2
    else
       pn  = real(ip,dp)
       t   = om**3 * x**pn
       dt  = (-3.0_dp*om**2*x**pn + pn*om**3*x**(pn-1.0_dp))/rcut
       d2t = ( 6.0_dp*om*x**pn - 6.0_dp*pn*om**2*x**(pn-1.0_dp)             &
             + pn*(pn-1.0_dp)*om**3*x**(pn-2.0_dp) )/rcut**2
    end if
  end subroutine jas_basis

  subroutine jastrow_init()
    if (.not. allocated(cjas)) then
       allocate(cjas(njas,2)) ; cjas = 0.0_dp
    end if
    ajas = jas_scale/wplasma
    call solve_f(ajas, 0.5_dp,  fanti)     ! unlike spins
    call solve_f(ajas, 0.25_dp, fpar)      ! like spins
    ushift_a = u_raw(rcut,ajas,fanti) ; uslope_a = du_raw(rcut,ajas,fanti)
    ushift_p = u_raw(rcut,ajas,fpar)  ; uslope_p = du_raw(rcut,ajas,fpar)
    if (verbose) write(*,'(a,3f12.6)') '# Jastrow  A, F_anti, F_par = ',    &
         ajas, fanti, fpar
  end subroutine jastrow_init

  ! returns u, du/dr, d2u/dr2 for a pair, spin-resolved
  subroutine jas_pair(r, like, u, du, d2u)
    real(dp), intent(in)  :: r
    logical,  intent(in)  :: like
    real(dp), intent(out) :: u, du, d2u
    real(dp) :: a, f, sh, sl, t, dt, d2t
    integer  :: ip, is
    if (r >= rcut) then
       u = 0.0_dp ; du = 0.0_dp ; d2u = 0.0_dp ; return
    end if
    a = ajas
    if (like) then
       f = fpar  ; sh = ushift_p ; sl = uslope_p
    else
       f = fanti ; sh = ushift_a ; sl = uslope_a
    end if
    u   = u_raw(r,a,f) - sh - (r-rcut)*sl
    du  = du_raw(r,a,f) - sl
    d2u = d2u_raw(r,a,f)
    ! flexible basis correction
    if (like) then ; is = 1 ; else ; is = 2 ; end if
    do ip = 1, njas
       call jas_basis(r, ip, t, dt, d2t)
       u   = u   + cjas(ip,is)*t
       du  = du  + cjas(ip,is)*dt
       d2u = d2u + cjas(ip,is)*d2t
    end do
  end subroutine jas_pair

end module jastrow_mod

!-----------------------------------------------------------------------
!  Photon modes and the electron-photon entangler
!
!  A(r;q) = c * sum_m lam_m eps_m q_m f_m(k_m . r),  f = cos or sin
!  Gamma_m(R) = sum_{i<j} eta_m(r_ij) (eps_m.r_ij) sin(k_m.r_ij)
!
!  eta_m(r) = g_ent * w_m * (1-r/rc)^3 ,   w_m = lam_m*c/omega_m
!
!  Note that Gamma_m vanishes identically for a k=0 (dipole) mode, which
!  is exactly the correct behaviour: in the dipole limit no entanglement
!  is needed.
!-----------------------------------------------------------------------
module photon_mod
  use kinds ; use consts ; use params
  implicit none
  integer :: nmode = 0
  real(dp), allocatable :: pk(:,:)      ! wave vector
  real(dp), allocatable :: peps(:,:)    ! polarization
  real(dp), allocatable :: pom(:)       ! omega_m
  real(dp), allocatable :: plam(:)      ! lambda_m
  real(dp), allocatable :: palpha(:)    ! Gaussian width parameter
  real(dp), allocatable :: pw(:)        ! entangler scale w_m
  integer,  allocatable :: pquad(:)     ! 0 = cos, 1 = sin
  logical :: use_ent = .false.

contains

  subroutine perp_pair(k, e1, e2)
    real(dp), intent(in)  :: k(3)
    real(dp), intent(out) :: e1(3), e2(3)
    real(dp) :: a(3), n
    if (abs(k(1)) < 0.9_dp*sqrt(dot_product(k,k)) .or.                      &
        dot_product(k,k) == 0.0_dp) then
       a = [1.0_dp,0.0_dp,0.0_dp]
    else
       a = [0.0_dp,1.0_dp,0.0_dp]
    end if
    if (dot_product(k,k) == 0.0_dp) then
       e1 = [1.0_dp,0.0_dp,0.0_dp] ; e2 = [0.0_dp,1.0_dp,0.0_dp] ; return
    end if
    e1 = a - k*dot_product(a,k)/dot_product(k,k)
    n = sqrt(dot_product(e1,e1)) ; e1 = e1/n
    e2 = [ k(2)*e1(3)-k(3)*e1(2), k(3)*e1(1)-k(1)*e1(3),                    &
           k(1)*e1(2)-k(2)*e1(1) ]
    n = sqrt(dot_product(e2,e2)) ; e2 = e2/n
  end subroutine perp_pair

  subroutine photon_init()
    integer :: ip
    real(dp) :: wt

    select case (trim(photon))
    case ('none')  ; nmode = 0
    case ('cavity'); nmode = max(1,min(npol,2))
    case default
       write(*,'(a)') '# ERROR: photon must be none|cavity' ; stop 1
    end select
    if (nmode == 0) return

    allocate(pk(3,nmode), peps(3,nmode), pom(nmode), plam(nmode),           &
             palpha(nmode), pw(nmode), pquad(nmode))
    do ip = 1, nmode
       pk(:,ip)   = 0.0_dp                 ! long-wavelength: A is uniform
       peps(:,ip) = 0.0_dp ; peps(ip,ip) = 1.0_dp
       pom(ip)    = omega_c
       plam(ip)   = lambda_c
       pquad(ip)  = 0
       ! diamagnetic renormalization: wtilde^2 = omega_c^2 + N lambda_c^2
       palpha(ip) = alpha_scale*sqrt(omega_c**2 + real(nelec,dp)*lambda_c**2)
       pw(ip)     = lambda_c/omega_c
    end do

    !  A is uniform, so the two-body entangler Gamma_m ~ sin(k.r_ij)
    !  vanishes identically.  That is correct, not a limitation: for a
    !  HOMOGENEOUS gas in the long-wavelength limit the total momentum is
    !  conserved, the ground state is an exact light-matter PRODUCT state,
    !  and the light-matter correlation energy is exactly zero
    !  [Rokaj et al., PRR 4, 013012 (2022)].  Breaking translation symmetry
    !  (an external potential) is what makes it nonzero.
    use_ent = .false.

    wt = sqrt(omega_c**2 + real(nelec,dp)*lambda_c**2)
    if (verbose) then
       write(*,'(a)') '# --- cavity ------------------------------'
       write(*,'(a,i0)')    '# polarizations           : ', nmode
       write(*,'(a,f13.6)') '# omega_c                 : ', omega_c
       write(*,'(a,f13.6)') '# lambda_c                : ', lambda_c
       write(*,'(a,f13.6)') '# sqrt(N)*lambda_c        : ',                 &
                            sqrt(real(nelec,dp))*lambda_c
       write(*,'(a,f13.6)') '# omega_tilde             : ', wt
       write(*,'(a,f13.6)') '# eta = sqrt(N)lam/omega  : ',                 &
                            sqrt(real(nelec,dp))*lambda_c/omega_c
       write(*,'(a,f13.6)') '# omega_plasma (matter)   : ', wplasma
       write(*,'(a)') '#   eta < 0.1 weak | 0.1-1 strong | >1 ultrastrong'
       !  Dimensionless axes of Weber et al., PRL 135, 126901 (2025).
       !  Their A = Q eps/sqrt(Omega V_c) with Q = sqrt(omega) q maps onto
       !  ours, A = lambda_c eps q, via   lambda_c^2 = eps^2 / V_c.
       write(*,'(a,f13.6)') '# x_eps = N lam^2 / (n^2/3 wt) : ',            &
            real(nelec,dp)*lambda_c**2/(dens**(2.0_dp/3.0_dp)*wt)
       write(*,'(a,f13.6)') '# x_Omega = wt / n^2/3         : ',            &
            wt/dens**(2.0_dp/3.0_dp)
       write(*,'(a)') '# -----------------------------------------'
    end if
  end subroutine photon_init

  !--- vector potential at position r for quadratures q ---------------
  subroutine afield(r, q, a)
    real(dp), intent(in)  :: r(3), q(nmode)
    real(dp), intent(out) :: a(3)
    integer  :: m
    a = 0.0_dp
    do m = 1, nmode
       a = a + plam(m)*q(m)*peps(:,m)      ! A = lambda_c eps q, uniform
    end do
  end subroutine afield

  !--- entangler radial function --------------------------------------
  !  Basis function a of the entangler radial factor:
  !      eta_a(r) = w_m * (1 - r/rc)^(a+2),   a = 1..nent
  !  Each vanishes with its first derivative at rc.  The amplitudes are
  !  applied analytically (see the linear solve in the main program), so
  !  these are always evaluated at unit amplitude.
  pure subroutine eta_f(r, m, ia, e, de, d2e)
    real(dp), intent(in)  :: r
    integer,  intent(in)  :: m, ia
    real(dp), intent(out) :: e, de, d2e
    real(dp) :: x, amp, pnu
    if (r >= rcut) then
       e = 0.0_dp ; de = 0.0_dp ; d2e = 0.0_dp ; return
    end if
    amp = pw(m)
    pnu = real(ia+2,dp)
    x   = 1.0_dp - r/rcut
    e   = amp*x**pnu
    de  = -amp*pnu*x**(pnu-1.0_dp)/rcut
    d2e = amp*pnu*(pnu-1.0_dp)*x**(pnu-2.0_dp)/rcut**2
  end subroutine eta_f

end module photon_mod

!-----------------------------------------------------------------------
!  ITEM 3: backflow.   x_i = r_i + sum_{j/=i} eta_bf(r_ij) (r_i - r_j)
!
!  eta_bf(r) = sum_q d_q B_q(r),   B_q(r) = (1-x)^3 x^(q-1),  x = r/rc
!  B_q(rc) = B_q'(rc) = 0, so the transformation is smooth at the cutoff.
!-----------------------------------------------------------------------
module backflow_mod
  use kinds ; use consts ; use params
  implicit none
  real(dp), allocatable :: dbf(:)
contains
  subroutine backflow_init()
    if (.not. allocated(dbf)) then
       allocate(dbf(nbf)) ; dbf = 0.0_dp
    end if
  end subroutine backflow_init

  pure subroutine bf_basis(r, iq, b, db, d2b)
    real(dp), intent(in)  :: r
    integer,  intent(in)  :: iq
    real(dp), intent(out) :: b, db, d2b
    real(dp) :: x, om, qn
    if (r >= rcut) then
       b = 0.0_dp ; db = 0.0_dp ; d2b = 0.0_dp ; return
    end if
    x = r/rcut ; om = 1.0_dp - x ; qn = real(iq-1,dp)
    b   = om**3
    db  = -3.0_dp*om**2
    d2b =  6.0_dp*om
    if (iq >= 2) then
       b   = om**3 * x**qn
       db  = -3.0_dp*om**2*x**qn + qn*om**3*x**(qn-1.0_dp)
       d2b =  6.0_dp*om*x**qn - 6.0_dp*qn*om**2*x**(qn-1.0_dp)
       if (iq >= 3) d2b = d2b + qn*(qn-1.0_dp)*om**3*x**(qn-2.0_dp)
    end if
    db  = db/rcut
    d2b = d2b/rcut**2
  end subroutine bf_basis

  pure subroutine eta_bf(r, e, de, d2e)
    real(dp), intent(in)  :: r
    real(dp), intent(out) :: e, de, d2e
    real(dp) :: b, db, d2b
    integer  :: iq
    e = 0.0_dp ; de = 0.0_dp ; d2e = 0.0_dp
    if (r >= rcut) return
    do iq = 1, nbf
       call bf_basis(r, iq, b, db, d2b)
       e = e + dbf(iq)*b ; de = de + dbf(iq)*db ; d2e = d2e + dbf(iq)*d2b
    end do
  end subroutine eta_bf
end module backflow_mod

!-----------------------------------------------------------------------
!  Complex linear algebra: Gauss-Jordan inverse with partial pivoting
!-----------------------------------------------------------------------
module linalg
  use kinds ; use consts
  implicit none
contains
  !  log|det A| by LU with partial pivoting (magnitude only: the phase
  !  cancels in |Psi|^2, which is all the Metropolis test needs).
  function zlogabsdet(n, a) result(ld)
    integer, intent(in) :: n
    complex(dp), intent(in) :: a(n,n)
    real(dp) :: ld, big
    complex(dp) :: w(n,n), t, f
    integer :: i,j,k,ip
    w = a ; ld = 0.0_dp
    do k = 1, n
       big = 0.0_dp ; ip = k
       do i = k, n
          if (abs(w(i,k)) > big) then ; big = abs(w(i,k)) ; ip = i ; end if
       end do
       if (big < 1.0e-300_dp) then ; ld = -1.0e300_dp ; return ; end if
       if (ip /= k) then
          do j = k, n ; t = w(k,j) ; w(k,j) = w(ip,j) ; w(ip,j) = t ; end do
       end if
       ld = ld + log(abs(w(k,k)))
       do i = k+1, n
          f = w(i,k)/w(k,k)
          do j = k+1, n ; w(i,j) = w(i,j) - f*w(k,j) ; end do
       end do
    end do
  end function zlogabsdet

  !  complex determinant by LU with partial pivoting
  function zdet(n, a) result(d)
    integer, intent(in) :: n
    complex(dp), intent(in) :: a(n,n)
    complex(dp) :: d, w(n,n), t, f
    integer :: i,j,k,ip
    real(dp) :: big
    w = a ; d = c1
    do k = 1, n
       big = 0.0_dp ; ip = k
       do i = k, n
          if (abs(w(i,k)) > big) then ; big = abs(w(i,k)) ; ip = i ; end if
       end do
       if (big < 1.0e-300_dp) then ; d = c0 ; return ; end if
       if (ip /= k) then
          do j = k, n ; t = w(k,j) ; w(k,j) = w(ip,j) ; w(ip,j) = t ; end do
          d = -d
       end if
       d = d*w(k,k)
       do i = k+1, n
          f = w(i,k)/w(k,k)
          do j = k+1, n ; w(i,j) = w(i,j) - f*w(k,j) ; end do
       end do
    end do
  end function zdet

  !  real matrix inverse (Gauss-Jordan) -- used for the Vandermonde solve
  subroutine rinv(n, a, ainv)
    integer, intent(in) :: n
    real(dp), intent(in) :: a(n,n)
    real(dp), intent(out) :: ainv(n,n)
    real(dp) :: w(n,2*n), big, t, piv, f
    integer :: i,j,k,ip
    w = 0.0_dp ; w(:,1:n) = a
    do i = 1, n ; w(i,n+i) = 1.0_dp ; end do
    do k = 1, n
       big = 0.0_dp ; ip = k
       do i = k, n
          if (abs(w(i,k)) > big) then ; big = abs(w(i,k)) ; ip = i ; end if
       end do
       if (ip /= k) then
          do j = 1, 2*n ; t = w(k,j) ; w(k,j) = w(ip,j) ; w(ip,j) = t ; end do
       end if
       piv = w(k,k) ; w(k,:) = w(k,:)/piv
       do i = 1, n
          if (i == k) cycle
          f = w(i,k)
          if (abs(f) > 0.0_dp) w(i,:) = w(i,:) - f*w(k,:)
       end do
    end do
    ainv = w(:,n+1:2*n)
  end subroutine rinv

  subroutine zinv(n, a, ainv, ok)
    integer, intent(in) :: n
    complex(dp), intent(in)  :: a(n,n)
    complex(dp), intent(out) :: ainv(n,n)
    logical, intent(out) :: ok
    complex(dp), allocatable :: w(:,:)
    complex(dp) :: piv, f, t
    integer :: i,j,k,ip
    real(dp) :: big
    allocate(w(n,2*n))
    w = c0
    w(:,1:n) = a
    do i = 1, n ; w(i,n+i) = c1 ; end do
    ok = .true.
    do k = 1, n
       big = 0.0_dp ; ip = k
       do i = k, n
          if (abs(w(i,k)) > big) then ; big = abs(w(i,k)) ; ip = i ; end if
       end do
       if (big < 1.0e-300_dp) then ; ok = .false. ; exit ; end if
       if (ip /= k) then
          do j = 1, 2*n
             t = w(k,j) ; w(k,j) = w(ip,j) ; w(ip,j) = t
          end do
       end if
       piv = w(k,k)
       w(k,:) = w(k,:)/piv
       do i = 1, n
          if (i == k) cycle
          f = w(i,k)
          if (abs(f) > 0.0_dp) w(i,:) = w(i,:) - f*w(k,:)
       end do
    end do
    if (ok) ainv = w(:,n+1:2*n)
    deallocate(w)
  end subroutine zinv
end module linalg

!=======================================================================
!  Main VMC engine
!=======================================================================
program heg_pf_vmc
  use kinds ; use consts ; use params ; use rng
  use ewald_mod ; use orbitals_mod ; use jastrow_mod
  use photon_mod ; use backflow_mod ; use linalg
  implicit none

  ! configuration
  real(dp), allocatable :: rel(:,:)          ! (3,nelec)
  real(dp), allocatable :: qph(:)            ! (nmode)
  complex(dp), allocatable :: dup(:,:), ddn(:,:), aup(:,:), adn(:,:)

  ! estimators
  real(dp) :: bl_e, bl_t, bl_v, bl_pa, bl_di, bl_ph, bl_e2, bl_im
  real(dp) :: sum_e, sum_e2, sum_t, sum_v, sum_pa, sum_di, sum_ph, sum_im
  real(dp), allocatable :: gr(:), sk(:), nph(:)
  real(dp) :: dr_gr, nsampl, nacc, ntry

  integer :: ib, is, id, i, m
  integer :: isweep = 0
  integer, parameter :: nrefresh = 20
  real(dp), allocatable :: gamsave(:,:), sumgam2(:)
  real(dp), allocatable :: gent(:), bacc(:), cacc(:,:), bvec(:), cmat(:,:)
  real(dp) :: a0v
  complex(dp) :: qt1r = (0.0_dp,0.0_dp), qt2r = (0.0_dp,0.0_dp)
  complex(dp), allocatable :: g0store(:,:), l0store(:)
  real(dp) :: logdet0 = 0.0_dp
  integer :: fnpts = 0
  real(dp), allocatable :: fspts(:), fvinv(:,:)
  complex(dp), allocatable :: fcf(:)
  real(dp) :: sum_q2 = 0.0_dp, sum_pq2 = 0.0_dp, n_q2 = 0.0_dp
  real(dp) :: kappa_run = 0.0_dp
  real(dp) :: cs_w = 0.0_dp, cs_wE = 0.0_dp, cs_E0 = 0.0_dp, cs_n = 0.0_dp, cs_w2 = 0.0_dp
  real(dp) :: cs_wT = 0.0_dp, cs_wET = 0.0_dp, cs_E0T = 0.0_dp, cs_nT = 0.0_dp
  real(dp) :: cs_w2T = 0.0_dp
  real(dp) :: cs_bl(20000), cs_bl0(20000)
  real(dp) :: cs_bw = 0.0_dp, cs_bwE = 0.0_dp, cs_bE0 = 0.0_dp, cs_bn = 0.0_dp
  real(dp) :: cs_block_delta(20000)
  integer  :: cs_nb = 0, cs_nblock = 0
  real(dp), allocatable :: cs_twise(:)
  ! ---- multi-kappa grid accumulators (index = grid point) ----
  real(dp), allocatable :: ck_grid(:)                     ! kappa values
  real(dp), allocatable :: ck_w(:), ck_wE(:), ck_w2(:)    ! this twist
  real(dp), allocatable :: ck_bw(:), ck_bwE(:)            ! this block
  real(dp), allocatable :: ck_wT(:), ck_wET(:), ck_w2T(:) ! all twists
  real(dp), allocatable :: ck_block(:,:)   ! (20000,nk) block E_c within twist
  real(dp), allocatable :: ck_ball(:,:)    ! (20000,nk) block E_c, all twists
  real(dp), allocatable :: ck_bl(:,:)      ! (20000,nk) twist E_c
  real(dp), allocatable :: ck_twise(:,:)   ! (20000,nk) paired SE per twist
  integer  :: ck_gnb = 0                   ! global block counter
  real(dp), allocatable :: qbar(:), uph(:)      ! displacement and q-qbar
  real(dp), allocatable :: dvec(:), mmat(:,:), dacc(:), macc(:,:)
  real(dp), allocatable :: xbf(:,:)          ! backflow quasi-coordinates
  real(dp) :: logdet                          ! log|D_up D_dn| (backflow mode)
  integer  :: npar, njas_act, nbf_act, nkap_act
  complex(dp), allocatable :: opar(:)         ! parameter log-derivatives
  real(dp), allocatable :: sr_o(:), sr_oe(:), sr_oo(:,:), sr_par(:)
  real(dp), allocatable :: sr_oim(:)
  real(dp) :: sr_eim
  real(dp) :: sr_e
  complex(dp), allocatable :: bfg(:,:), bfl(:)  ! grad/lap of lnD with backflow
  complex(dp), allocatable :: wmat(:,:,:)
  real(dp) :: el_re, el_im, tt, vv, pa, di, ph, c0v, c1v, c2v
  real(dp) :: accwin, fac, tau_floor
  real(dp) :: tau_ceiling
  real(dp) :: sum_c0, sum_c1, sum_c2
  real(dp), allocatable :: blocke(:), blocki(:), twiste(:)
  integer :: itw, neq, nbtot, iopt
  real(dp) :: twe, s1t, s2t, qbrms, qbsum, ptsum, kap0
  integer  :: istage, nstage
  logical  :: ent_save
  real(dp) :: stage_e(2), stage_err(2), tau0
  real(dp), allocatable :: stage_bl(:,:), rel0(:,:)

  call read_input()
  call rng_seed(seed)
  call ewald_init()
  call orbitals_init()
  call jastrow_init()
  call photon_init()
  call refresh_response()   ! needs peps/lambda_c: MUST follow photon_init
  call backflow_init()
  if (opt_kappa .and. kappa_ph == 0.0_dp) kappa_ph = 0.5_dp
  if (kappa_ph /= 0.0_dp) then
     if (.not. vext_on) then
        write(*,'(a)') '# ERROR: kappa_ph needs vext_v /= 0 (a homogeneous'
        write(*,'(a)') '#        gas has no light-matter correlation at all).'
        stop 1
     end if
     if (nmode /= 1) then
        write(*,'(a)') '# ERROR: kappa_ph currently supports npol = 1.'
        stop 1
     end if
     !  |Psi_T|^2 now depends on q through the determinant, so the exact
     !  quadratic solve for qbar no longer applies. At zero twist qbar = 0
     !  by time reversal anyway (<P_tot> = 0 for a real ground state).
     opt_qbar = .false.
     write(*,'(a,f8.4)') '# photon-dressed orbitals ON, kappa = ', kappa_ph
     write(*,'(a)') '#   (opt_qbar disabled; photon sampled by Metropolis)'
  end if
  if (use_bf .and. vext_on) then
     write(*,'(a)') '# ***************************************************'
     write(*,'(a)') '# EXPERIMENTAL: backflow with v_ext /= 0.'
     write(*,'(a)') '#   The local energy is correct -- the dbf=0 self-test'
     write(*,'(a)') '#   reproduces the direct path to 1e-15. But SAMPLING'
     write(*,'(a)') '#   shows a 15x larger Var(E_L) than the equivalent'
     write(*,'(a)') '#   non-backflow run at dbf=0, which cannot be right,'
     write(*,'(a)') '#   and the optimized energy comes out HIGHER.'
     write(*,'(a)') '#   With plane waves (vext_v=0) the same test is clean,'
     write(*,'(a)') '#   so the fault is in this combination specifically.'
     write(*,'(a)') '#   DO NOT USE FOR PRODUCTION.'
     write(*,'(a)') '# ***************************************************'
  end if

  call banner()

  allocate(rel(3,nelec))
  if (nmode > 0) then ; allocate(qph(nmode)) ; else ; allocate(qph(1)) ; end if
  qph = 0.0_dp
  allocate(dup(nup,nup), ddn(ndn,ndn), aup(nup,nup), adn(ndn,ndn))
  allocate(gr(nbins_gr), sk(nvec_g), nph(max(nmode,1)))
  allocate(gamsave(max(nmode,1),nent)) ; gamsave = 0.0_dp
  allocate(sumgam2(max(nmode,1)))       ; sumgam2 = 0.0_dp
  allocate(gent(nent), bacc(nent), cacc(nent,nent))
  allocate(bvec(nent), cmat(nent,nent))
  allocate(qbar(max(nmode,1)), uph(max(nmode,1)))
  allocate(dvec(max(nmode,1)), mmat(max(nmode,1),max(nmode,1)))
  allocate(dacc(max(nmode,1)), macc(max(nmode,1),max(nmode,1)))
  qbar = 0.0_dp ; uph = 0.0_dp ; dacc = 0.0_dp ; macc = 0.0_dp
  allocate(xbf(3,nelec), bfg(3,nelec), bfl(nelec))
  allocate(g0store(3,nelec), l0store(nelec))
  allocate(wmat(3,nelec,nelec))
  njas_act = 0 ; if (opt_jas) njas_act = njas
  nbf_act  = 0 ; if (use_bf)  nbf_act  = nbf
  nkap_act = 0 ; if (opt_kappa) nkap_act = 1
  npar = 2*njas_act + nbf_act + nkap_act
  if (npar == 0) npar = 1
  allocate(opar(npar), sr_o(npar), sr_oe(npar), sr_oo(npar,npar))
  allocate(sr_oim(npar))
  allocate(sr_par(npar))
  kap0 = kappa_ph
  gent = 0.0_dp ; gent(1) = g_ent
  allocate(blocke(nblocks*ntwist), blocki(nblocks*ntwist))
  allocate(twiste(ntwist))
  allocate(cs_twise(ntwist)) ; cs_twise = 0.0_dp
  allocate(stage_bl(nblocks*ntwist,2)) ; stage_bl = 0.0_dp
  if (nkappa > 0) then
     if (.not. (corr_ref .and. kappa_ph /= 0.0_dp)) then
        write(*,'(a)') '# ERROR: nkappa > 0 needs corr_ref=.true. and kappa_ph /= 0.'
        stop 1
     end if
     if (nkappa > 64) then
        write(*,'(a)') '# ERROR: nkappa must be <= 64.' ; stop 1
     end if
     if (nkappa > 1 .and. kappa_max <= kappa_min) then
        write(*,'(a)') '# ERROR: kappa_max must exceed kappa_min.' ; stop 1
     end if
     allocate(ck_grid(nkappa), ck_w(nkappa), ck_wE(nkappa), ck_w2(nkappa))
     allocate(ck_bw(nkappa), ck_bwE(nkappa))
     allocate(ck_wT(nkappa), ck_wET(nkappa), ck_w2T(nkappa))
     allocate(ck_block(20000,nkappa), ck_ball(20000,nkappa))
     allocate(ck_bl(20000,nkappa), ck_twise(20000,nkappa))
     do i = 1, nkappa
        if (nkappa == 1) then
           ck_grid(i) = kappa_min
        else
           ck_grid(i) = kappa_min + (kappa_max-kappa_min)*real(i-1,dp)/real(nkappa-1,dp)
        end if
     end do
     ck_w = 0.0_dp ; ck_wE = 0.0_dp ; ck_w2 = 0.0_dp
     ck_bw = 0.0_dp ; ck_bwE = 0.0_dp
     ck_wT = 0.0_dp ; ck_wET = 0.0_dp ; ck_w2T = 0.0_dp
     ck_block = 0.0_dp ; ck_ball = 0.0_dp ; ck_bl = 0.0_dp ; ck_twise = 0.0_dp
  end if
  dr_gr = rcut/real(nbins_gr,dp)
  gr = 0.0_dp ; sk = 0.0_dp ; nph = 0.0_dp

  ! ---- initial configuration ----
  do i = 1, nelec
     rel(:,i) = [urand(),urand(),urand()]*boxl
  end do
  call build_slater()
  call photon_heatbath()
  allocate(rel0(3,nelec)) ; rel0 = rel
  tau0 = tau

  if (nfock >= 0) then
     if (.not. vext_on) then
        write(*,'(a)') '# ERROR: nfock needs vext_v /= 0.' ; stop 1
     end if
     write(*,'(a)') '#  Fock-expansion ansatz. Validated on the N=2 ED'
     write(*,'(a)') '#  benchmark: captures 86 / 66 / 55 % of the exact E_c'
     write(*,'(a)') '#  at lambda_c = 0.3 / 0.6 / 1.0, vs 74 / 58 / 50 % for'
     write(*,'(a)') '#  the kappa-dressed ansatz and 81 / 64 / 54 % for PT.'
     write(*,'(a)') '#  nfock = 0 reproduces the product state E_CS.'
     write(*,'(a)') '#  NOTE: nfock > 1 currently adds nothing -- g_2 is'
     write(*,'(a)') '#  near-null and gets S-truncated. The bottleneck is'
     write(*,'(a)') '#  the FORM of G_1 (fixed to the PT response), not the'
     write(*,'(a)') '#  photon-number expansion.'
     call fock_driver()
     stop
  end if

  ! ---- SELF-TEST: at dbf=0 the backflow code path must reproduce the
  !      direct path to machine precision on an identical configuration.
  !      This exercises the full Jacobian / Laplacian chain rule.
  if (selftest) call run_selftest()

  ! ============ E_CS REFERENCE: two-stage driver ===================
  !  Stage 1 : entangler ON.  Optimize EVERYTHING (Jastrow, backflow,
  !            qbar, entangler amplitudes) and measure the full energy E.
  !  Stage 2 : the SAME wavefunction with the entangler switched off, i.e.
  !            a light-matter product state (Slater-Jastrow x squeezed
  !            coherent state with <A> /= 0).  No re-optimization.
  !
  !  The order matters.  Re-optimizing the matter part separately in each
  !  stage makes the two random walks diverge and destroys the correlated
  !  cancellation -- in tests that left a +-2 mHa residual on a signal of
  !  ~1 uHa, and even produced a positive E_c.  Sharing one wavefunction
  !  keeps |Psi_T|^2 identical (the entangler is a pure phase), so the two
  !  walks are bit-identical and the difference carries NO pairing noise.
  !  The price is that E_CS is not re-relaxed, so it is an upper bound on
  !  the true product-state minimum; the slack is second order in g* and
  !  therefore negligible whenever g* is small.
  !  E_c,el-ph = E - E_CS  is then the light-matter correlation energy in
  !  the sense of Weber et al., PRL 135, 126901 (2025).  Subtracting a
  !  reference computed on the same finite cell cancels the toroidal
  !  magnetic term at leading order, which otherwise swamps the signal.
  !  Both stages are re-seeded identically so the twists coincide and the
  !  difference is a correlated-sampling estimate.
  ent_save = use_ent
  nstage = 1
  if (ecs_ref .and. ent_save) nstage = 2

  do istage = 1, nstage

  ! ---- global accumulators ----
  sum_e=0 ; sum_e2=0 ; sum_t=0 ; sum_v=0 ; sum_pa=0 ; sum_di=0
  sum_ph=0 ; sum_im=0 ; nsampl=0 ; nacc=0 ; ntry=0
  sum_c0=0 ; bacc=0.0_dp ; cacc=0.0_dp ; dacc=0.0_dp ; macc=0.0_dp
  gr = 0.0_dp ; sk = 0.0_dp ; nph = 0.0_dp ; sumgam2 = 0.0_dp
  nbtot = 0 ; qbsum = 0.0_dp ; ptsum = 0.0_dp

  if (nstage == 2) then
     !  Re-seeding alone is not enough to pair the two stages: stage 2 would
     !  start from wherever stage 1 finished, so the same random numbers act
     !  on different configurations and the walks diverge. Restoring the
     !  initial configuration as well makes the two walks IDENTICAL whenever
     !  |Psi_T|^2 matches -- which it does here, because the entangler is a
     !  pure phase and qbar is common. The difference then carries almost no
     !  variance at all.
     if (istage == 1) then
        use_ent = ent_save
        write(*,'(a)') '#'
        write(*,'(a)') '# ===== STAGE 1/2: full correlated energy E ========='
     else
        use_ent = .false. ; gent = 0.0_dp
        write(*,'(a)') '#'
        write(*,'(a)') '# ===== STAGE 2/2: product-state reference E_CS ====='
        write(*,'(a)') '#   (same wavefunction, entangler off; no reopt)'
     end if
  end if

  ! ================= WAVEFUNCTION OPTIMIZATION =====================
  !  Stage 2 deliberately reuses stage 1's optimized parameters.
  if (istage == 1) then
     sr_par = 0.0_dp ; qbar = 0.0_dp
     if (allocated(cjas)) cjas = 0.0_dp
     if (allocated(dbf))  dbf  = 0.0_dp
  end if
  if ((opt_jas .or. use_bf .or. opt_kappa) .and. istage == 1) then
     write(*,'(a)') '#'
     write(*,'(a,i0,a,i0,a)') '# OPTIMIZING wavefunction: ', npar,          &
          ' parameters, ', nopt, ' SR iterations'
     write(*,'(a)') '#   iter      E/N            |grad|'
     do iopt = 1, nopt
        call opt_pass()
        call sr_update(iopt)
        write(*,'(i8,2es15.6,a,4es11.3)') iopt, sr_e/nelec,                 &
             sqrt(dot_product(2.0_dp*(sr_oe-sr_o*sr_e-sr_oim*sr_eim),        &
                    2.0_dp*(sr_oe-sr_o*sr_e-sr_oim*sr_eim)))/nelec,        &
             '   p:', sr_par(1:min(npar,4))
     end do
     call jastrow_init()      ! refresh cached shifts (A,F unchanged)
     write(*,'(a)') '#   final parameters:'
     if (opt_jas) write(*,'(a,8es12.4)') '#     cjas(like)   = ', cjas(1:njas,1)
     if (opt_jas) write(*,'(a,8es12.4)') '#     cjas(unlike) = ', cjas(1:njas,2)
     if (use_bf)  write(*,'(a,8es12.4)') '#     dbf          = ', dbf
     if (opt_kappa) write(*,'(a,f12.6)') '#     kappa_ph     = ', kappa_ph
  end if

  !  Correlated sampling: drive the walk with the kappa = 0 wavefunction.
  if (corr_ref .and. kappa_ph /= 0.0_dp) then
     kappa_run = kappa_ph
     kappa_ph  = 0.0_dp
     !  The initial build_slater()/photon_heatbath() above ran at
     !  kappa = kappa_run, so the inverse matrices are those of the DRESSED
     !  determinant: rebuild at kappa = 0 so the Sherman-Morrison chain starts
     !  consistent (previously it was inconsistent for the first <= nrefresh
     !  equilibration sweeps) and so the walk -- and hence a
     !  common-random-numbers comparison across kappa_ph values -- does not
     !  depend on kappa_run.  (The independence-Metropolis heat bath at
     !  kappa /= 0 also drew one extra random number; re-seed so the stream
     !  is the same for every kappa_ph.)
     call rng_seed(seed)
     do i = 1, nelec
        rel(:,i) = [urand(),urand(),urand()]*boxl
     end do
     call build_slater()
     call photon_heatbath()
     rel0 = rel
     write(*,'(a)') '#'
     write(*,'(a,f9.5)') '# CORRELATED SAMPLING: walk driven by kappa = 0,'//&
          ' reweighted to kappa =', kappa_run
     write(*,'(a)') '#   E_CS and E come from the SAME configurations.'
     if (nkappa > 0) write(*,'(a,i0,a,f6.3,a,f6.3,a)')                        &
          '#   plus a kappa grid of ', nkappa, ' points on [', kappa_min,      &
          ',', kappa_max, '] for E_c(kappa*).'
  end if

  !  Re-seed HERE, after optimization: stage 1 runs the optimizer and so
  !  consumes random numbers that stage 2 does not.  Re-seeding at the top
  !  of the stage would therefore leave the two PRODUCTION walks out of
  !  step. Re-seeding here, and restoring both the initial configuration
  !  and the auto-tuned tau, makes them identical.
  if (nstage == 2) then
     call rng_seed(seed)
     rel = rel0
     tau = tau0
     call build_slater()
  end if

  if (ntwist > 1) then
     write(*,'(a)') '#'
     write(*,'(a,i0,a)') '# TWIST AVERAGING over ', ntwist,                  &
          ' twists in the first BZ'
     if (nmode > 0) write(*,'(a)') '#  NOTE: at finite twist the total '//   &
          'canonical momentum is nonzero, so the'
     if (nmode > 0) write(*,'(a)') '#  paramagnetic term no longer '//       &
          'vanishes and the exact dipole benchmark'
     if (nmode > 0) write(*,'(a)') '#  is broken by an O(1/N) amount. '//    &
          'Use ntwist=1 to verify it.'
  end if

  do itw = 1, ntwist
     ! TABC twist selection.  Deterministic Monkhorst-Pack grids reduce
     ! integration noise and make production runs exactly reproducible.
     if (ntwist > 1) then
        if (twist_mode == 0) then
           theta = [urand(),urand(),urand()] - 0.5_dp
        else if (twist_mode == 1) then
           call mp_twist(itw, theta)
        else
           write(*,'(a,i0)') '# ERROR: twist_mode must be 0 or 1; got ', twist_mode
           stop 1
        end if
        call orbitals_init()
        call refresh_response()
        call build_slater()
     end if

     ! ---- equilibration, with optional tau auto-tuning --------------
     !  Acceptance near 1 is NOT a good sign: it means the step is far
     !  smaller than optimal and successive samples are highly correlated.
     nacc = 0.0_dp ; ntry = 0.0_dp
     neq = nequil
     if (itw > 1) neq = max(nequil/4, 200)     ! already near equilibrium
     tau_floor = 1.0e-4_dp
     tau_ceiling = max(2.0_dp, 0.50_dp*boxl**2)
     ! Tune over most of equilibration, including short smoke tests.  The
     ! controller acts in log(tau), and is deliberately responsive when
     ! acceptance is near one so the chain does not remain sticky.
     do is = 1, neq
        call sweep()
        call photon_heatbath()
        if (tune_tau .and. mod(is,10) == 0 .and. is <= max(10,int(0.80_dp*real(neq,dp)))) then
           accwin = nacc/max(ntry,1.0_dp)
           ! Robbins-Monro-style log-step update.  The MALA-like proposal
           ! used here is well served by a target acceptance around 0.57.
           fac = exp(1.5_dp*(accwin-acc_target))
           fac = min(max(fac,0.55_dp),1.90_dp)
           tau = min(tau_ceiling, max(tau_floor, tau*fac))
           nacc = 0.0_dp ; ntry = 0.0_dp
        end if
     end do
     if (itw == 1) then
        write(*,'(a,f7.3)') '# equilibration acceptance = ',                 &
             nacc/max(ntry,1.0_dp)
        if (tune_tau) write(*,'(a,f10.4)') '# tuned tau                = ', tau
        write(*,'(a)') '#'
        if (ntwist == 1) write(*,'(a)') '#  block      E/N            '//    &
             'T/N          V/N        Epara/N      Edia/N       Eph/N'
        if (ntwist >  1) write(*,'(a)') '#  twist     E/N           +/-'
     end if

     ! qbar is driven by <eps.P_tot>, which depends on the twist, so it
     ! must be re-solved for EVERY twist, not once for the run.
     if (nmode > 0 .and. opt_qbar) then
        call qbar_pass()
        qbrms = 0.0_dp
        do m = 1, nmode ; qbrms = qbrms + qbar(m)**2 ; end do
        qbrms = sqrt(qbrms/nmode)
        qbsum = qbsum + qbrms
     end if

     if (do_pt .and. vext_on) ptsum = ptsum + pt_energy()

     twe = 0.0_dp
     do ib = 1, nblocks
        bl_e=0 ; bl_e2=0 ; bl_t=0 ; bl_v=0 ; bl_pa=0 ; bl_di=0 ; bl_ph=0
        bl_im=0
        cs_bw = 0.0_dp ; cs_bwE = 0.0_dp ; cs_bE0 = 0.0_dp ; cs_bn = 0.0_dp
        if (nkappa > 0) then ; ck_bw = 0.0_dp ; ck_bwE = 0.0_dp ; end if
        do is = 1, nsteps
           do id = 1, ndecorr
              call sweep()
              call photon_heatbath()
           end do
           call local_energy(a0v, bvec, cmat, dvec, mmat, el_im,        &
                             tt, vv, pa, di, ph)
           if (corr_ref .and. kappa_run /= 0.0_dp) call corr_measure(a0v)
           el_re = a0v + dot_product(gent,bvec)                             &
                       + dot_product(gent, matmul(cmat,gent))
           sum_c0 = sum_c0 + a0v
           bacc = bacc + bvec ; cacc = cacc + cmat
           dacc = dacc + dvec ; macc = macc + mmat
           bl_e  = bl_e  + el_re ; bl_e2 = bl_e2 + el_re**2
           bl_im = bl_im + el_im
           bl_t  = bl_t  + tt ; bl_v = bl_v + vv
           bl_pa = bl_pa + pa ; bl_di = bl_di + di ; bl_ph = bl_ph + ph
           call accumulate_gr()
           call accumulate_sk()
           call accumulate_nph()
           nsampl = nsampl + 1.0_dp
        end do
        bl_e=bl_e/nsteps ; bl_e2=bl_e2/nsteps ; bl_im=bl_im/nsteps
        bl_t=bl_t/nsteps ; bl_v=bl_v/nsteps
        bl_pa=bl_pa/nsteps ; bl_di=bl_di/nsteps ; bl_ph=bl_ph/nsteps
        if (corr_ref .and. cs_bn > 0.0_dp .and. cs_bw > 0.0_dp) then
           cs_nblock = cs_nblock + 1
           if (cs_nblock <= 20000) cs_block_delta(cs_nblock) = &
                (cs_bwE/cs_bw - cs_bE0/cs_bn)/nelec
           if (nkappa > 0 .and. cs_nblock <= 20000) then
              ck_gnb = min(ck_gnb + 1, 20000)
              do i = 1, nkappa
                 ck_block(cs_nblock,i) = (ck_bwE(i)/ck_bw(i) - cs_bE0/cs_bn)/nelec
                 ck_ball(ck_gnb,i)     = ck_block(cs_nblock,i)
              end do
           end if
        end if
        nbtot = nbtot + 1
        blocke(nbtot) = bl_e/nelec ; blocki(nbtot) = bl_im/nelec
        !  block-resolved E_c: the error bar comes from the scatter of these,
        !  which is the only honest uncertainty on a correlated-sampling
        !  ratio estimator (the per-sample variance would understate it).
        !  (E_c is accumulated per TWIST below, not per block: blocks within
        !   a twist share a walker and are correlated, which made the block
        !   error underestimate the true scatter by a factor 2.2-2.7.)
        twe = twe + bl_e/nelec
        sum_e =sum_e +bl_e  ; sum_e2=sum_e2+bl_e2 ; sum_im=sum_im+bl_im
        sum_t =sum_t +bl_t  ; sum_v =sum_v +bl_v
        sum_pa=sum_pa+bl_pa ; sum_di=sum_di+bl_di ; sum_ph=sum_ph+bl_ph
        if (ntwist == 1) write(*,'(i8,6es14.6)') ib, bl_e/nelec,             &
             bl_t/nelec, bl_v/nelec, bl_pa/nelec, bl_di/nelec, bl_ph/nelec
     end do

     !  close the twist: store its E_c and reset. Twists are independent
     !  (fresh equilibration, independent theta), so their scatter is the
     !  honest error. Block-level scatter underestimates it by ~2.5x.
     if (corr_ref .and. cs_n > 0.0_dp .and. cs_w /= 0.0_dp) then
        cs_nb = min(cs_nb + 1, 20000)
        cs_bl(cs_nb) = (cs_wE/cs_w - cs_E0/cs_n)/nelec
        cs_twise(cs_nb) = autocorr_se(cs_block_delta(1:cs_nblock), cs_nblock)
        cs_wT = cs_wT + cs_w ; cs_wET = cs_wET + cs_wE
        cs_w2T = cs_w2T + cs_w2
        if (nkappa > 0) then
           do i = 1, nkappa
              ck_bl(cs_nb,i)    = (ck_wE(i)/ck_w(i) - cs_E0/cs_n)/nelec
              ck_twise(cs_nb,i) = autocorr_se(ck_block(1:cs_nblock,i), cs_nblock)
              ck_wT(i)  = ck_wT(i)  + ck_w(i)
              ck_wET(i) = ck_wET(i) + ck_wE(i)
              ck_w2T(i) = ck_w2T(i) + ck_w2(i)
           end do
           ck_w = 0.0_dp ; ck_wE = 0.0_dp ; ck_w2 = 0.0_dp
        end if
        cs_E0T = cs_E0T + cs_E0 ; cs_nT = cs_nT + cs_n
        cs_w = 0.0_dp ; cs_wE = 0.0_dp ; cs_E0 = 0.0_dp ; cs_n = 0.0_dp ; cs_w2 = 0.0_dp
        cs_nblock = 0
     end if

     twiste(itw) = twe/nblocks
     if (ntwist > 1) then
        ! within-twist error from this twist's own blocks
        s1t = 0.0_dp ; s2t = 0.0_dp
        do ib = nbtot-nblocks+1, nbtot
           s1t = s1t + blocke(ib) ; s2t = s2t + blocke(ib)**2
        end do
        s2t = sqrt(max(s2t/nblocks-(s1t/nblocks)**2,0.0_dp)                  &
                   /real(nblocks-1,dp))
        write(*,'(i8,2es15.6)') itw, twiste(itw), s2t
     end if
  end do

  ! ---- stage summary ----
  s1t = 0.0_dp ; s2t = 0.0_dp
  if (ntwist > 1) then
     do ib = 1, ntwist
        s1t = s1t + twiste(ib) ; s2t = s2t + twiste(ib)**2
     end do
     stage_e(istage)   = s1t/ntwist
     stage_err(istage) = sqrt(max(s2t/ntwist-(s1t/ntwist)**2,0.0_dp)         &
                              /real(ntwist-1,dp))
  else
     do ib = 1, nbtot
        s1t = s1t + blocke(ib) ; s2t = s2t + blocke(ib)**2
     end do
     stage_e(istage)   = s1t/nbtot
     stage_err(istage) = sqrt(max(s2t/nbtot-(s1t/nbtot)**2,0.0_dp)           &
                              /real(nbtot-1,dp))
  end if
  stage_bl(1:nbtot,istage) = blocke(1:nbtot)

  end do   ! istage

  call report()
  if (nstage == 2) call ecs_report()
  if (corr_ref) call corr_report()
  call write_gr()
  call write_sk()

contains

  !-------------------------------------------------------------------
  ! Deterministic 3D Monkhorst-Pack twist grid.  Require ntwist = n^3.
  subroutine mp_twist(itw_, th)
    integer, intent(in) :: itw_
    real(dp), intent(out) :: th(3)
    integer :: nside, idx, i1, i2, i3
    nside = nint(real(ntwist,dp)**(1.0_dp/3.0_dp))
    if (nside < 1 .or. nside**3 /= ntwist) then
       write(*,'(a,i0,a)') '# ERROR: deterministic twist_mode=1 requires ntwist=nside^3; got ', ntwist, '.'
       stop 1
    end if
    idx = itw_ - 1
    i1 = mod(idx,nside)
    i2 = mod(idx/nside,nside)
    i3 = idx/(nside*nside)
    th = [ (real(i1,dp)+0.5_dp)/real(nside,dp)-0.5_dp, &
           (real(i2,dp)+0.5_dp)/real(nside,dp)-0.5_dp, &
           (real(i3,dp)+0.5_dp)/real(nside,dp)-0.5_dp ]
  end subroutine mp_twist

  !-------------------------------------------------------------------
  subroutine banner()
    write(*,'(a)') '# ===================================================='
    write(*,'(a)') '#  VMC : 3D HEG + quantized field (velocity gauge)'
    write(*,'(a)') '# ===================================================='
    write(*,'(a,i0)')     '# N electrons  : ', nelec
    write(*,'(a,f10.4)')  '# rs           : ', rs
    write(*,'(a,f10.4)')  '# box L        : ', boxl
    write(*,'(a,f10.4)')  '# k_F          : ', kfermi
    write(*,'(a,f10.4)')  '# omega_p      : ', wplasma
    write(*,'(a,a)')      '# photon model : ', trim(photon)
    write(*,'(a,f10.4)')  '# g_ent        : ', g_ent
    write(*,'(a,i0)')     '# Ewald G vecs : ', nvec_g
  end subroutine banner

  !-------------------------------------------------------------------
  !  Slater matrices and their inverses, from scratch
  !-------------------------------------------------------------------
  subroutine build_slater()
    integer :: i,j,k
    logical :: ok
    real(dp) :: kr
    complex(dp) :: rw(max(nup,ndn))
    do i = 1, nelec
       do k = 1, 3
          rel(k,i) = rel(k,i) - boxl*floor(rel(k,i)/boxl)
       end do
    end do
    call build_xbf()
    do i = 1, nup
       call orb_row(xbf(:,i), nup, rw(1:nup))
       dup(i,1:nup) = rw(1:nup)
    end do
    do i = 1, ndn
       call orb_row(xbf(:,nup+i), ndn, rw(1:ndn))
       ddn(i,1:ndn) = rw(1:ndn)
    end do
    call zinv(nup, dup, aup, ok)
    if (.not. ok) then ; write(*,*) '# singular up matrix' ; stop 1 ; end if
    call zinv(ndn, ddn, adn, ok)
    if (.not. ok) then ; write(*,*) '# singular dn matrix' ; stop 1 ; end if
    if (use_bf) logdet = zlogabsdet(nup,dup) + zlogabsdet(ndn,ddn)
  end subroutine build_slater

  !--- log|det| only: what the backflow Metropolis test needs ---------
  function bf_logdet() result(ld)
    real(dp) :: ld, kr
    complex(dp) :: mu(nup,nup), md(ndn,ndn)
    integer :: i,j
    call build_xbf()
    do i = 1, nup ; do j = 1, nup
       kr = dot_product(korb(:,j), xbf(:,i))
       mu(i,j) = cmplx(cos(kr), sin(kr), dp)
    end do ; end do
    do i = 1, ndn ; do j = 1, ndn
       kr = dot_product(korb(:,j), xbf(:,nup+i))
       md(i,j) = cmplx(cos(kr), sin(kr), dp)
    end do ; end do
    ld = zlogabsdet(nup,mu) + zlogabsdet(ndn,md)
  end function bf_logdet

  !-------------------------------------------------------------------
  !  Orbital row for electron i at position r  (spin channel resolved)
  !-------------------------------------------------------------------
  subroutine orb_row(r, ns, row)
    real(dp), intent(in)  :: r(3)
    integer,  intent(in)  :: ns
    complex(dp), intent(out) :: row(ns)
    integer :: j
    real(dp) :: kr
    complex(dp) :: dph(3,ns), d2p(ns)
    if (vext_on) then
       call orb_gen(r, ns, row, dph, d2p) ; return
    end if
    do j = 1, ns
       kr = dot_product(korb(:,j), r)
       row(j) = cmplx(cos(kr), sin(kr), dp)
    end do
  end subroutine orb_row

  !-------------------------------------------------------------------
  !  Slater log-gradient and (nabla^2 D)/D at electron i
  !-------------------------------------------------------------------
  subroutine slater_grad(iel, g, lap)
    integer, intent(in) :: iel
    complex(dp), intent(out) :: g(3), lap
    integer :: j, ii, ns
    complex(dp) :: row(max(nup,ndn)), w
    complex(dp) :: dph(3,max(nup,ndn)), d2p(max(nup,ndn))
    if (iel <= nup) then
       ns = nup ; ii = iel
    else
       ns = ndn ; ii = iel - nup
    end if
    g = c0 ; lap = c0
    if (vext_on) then
       call orb_gen(rel(:,iel), ns, row(1:ns), dph(:,1:ns), d2p(1:ns))
       do j = 1, ns
          if (iel <= nup) then ; w = aup(j,ii) ; else ; w = adn(j,ii) ; end if
          g   = g   + w*dph(:,j)
          lap = lap + w*d2p(j)
       end do
       return
    end if
    call orb_row(rel(:,iel), ns, row(1:ns))
    do j = 1, ns
       if (iel <= nup) then ; w = aup(j,ii)*row(j)
       else                 ; w = adn(j,ii)*row(j) ; end if
       g   = g + iu*korb(:,j)*w
       lap = lap - k2orb(j)*w
    end do
  end subroutine slater_grad

  !-------------------------------------------------------------------
  !  Jastrow log-gradient and Laplacian at electron i:
  !     gj = grad_i (-U),  lj = lap_i (-U)
  !-------------------------------------------------------------------
  subroutine jastrow_grad(iel, gj, lj)
    integer, intent(in) :: iel
    real(dp), intent(out) :: gj(3), lj
    integer :: j
    real(dp) :: s(3), r, u, du, d2u
    logical  :: like
    gj = 0.0_dp ; lj = 0.0_dp
    do j = 1, nelec
       if (j == iel) cycle
       s = rel(:,iel) - rel(:,j)
       call min_image(s)
       r = sqrt(dot_product(s,s))
       if (r >= rcut .or. r < 1.0e-12_dp) cycle
       like = ((iel <= nup) .eqv. (j <= nup))
       call jas_pair(r, like, u, du, d2u)
       gj = gj - du*s/r
       lj = lj - (d2u + 2.0_dp*du/r)
    end do
  end subroutine jastrow_grad

  !-------------------------------------------------------------------
  !  Jastrow exponent difference for moving electron iel to rnew
  !-------------------------------------------------------------------
  function jastrow_delta(iel, rnew) result(deltau)
    integer, intent(in) :: iel
    real(dp), intent(in) :: rnew(3)
    real(dp) :: deltau
    integer :: j
    real(dp) :: s(3), r, uo, un, duu, d2uu
    logical :: like
    deltau = 0.0_dp
    do j = 1, nelec
       if (j == iel) cycle
       like = ((iel <= nup) .eqv. (j <= nup))
       s = rel(:,iel) - rel(:,j) ; call min_image(s)
       r = sqrt(dot_product(s,s)) ; call jas_pair(r, like, uo, duu, d2uu)
       s = rnew - rel(:,j)        ; call min_image(s)
       r = sqrt(dot_product(s,s)) ; call jas_pair(r, like, un, duu, d2uu)
       deltau = deltau + (un - uo)
    end do
  end function jastrow_delta

  !-------------------------------------------------------------------
  !  Entangler Gamma_m and its derivatives at electron iel.
  !  Gamma_m = sum_{i<j} eta(r_ij) (eps.r_ij) sin(k.r_ij)
  !-------------------------------------------------------------------
  subroutine entangler_all(gam)
    real(dp), intent(out) :: gam(nmode,nent)
    integer :: i,j,m,ia
    real(dp) :: s(3), r, e, de, d2e, p, sn
    gam = 0.0_dp
    if (.not. use_ent) return
    do i = 1, nelec-1
       do j = i+1, nelec
          s = rel(:,i) - rel(:,j) ; call min_image(s)
          r = sqrt(dot_product(s,s))
          if (r >= rcut) cycle
          do m = 1, nmode
             p  = dot_product(peps(:,m), s)
             sn = sin(dot_product(pk(:,m), s))
             do ia = 1, nent
                call eta_f(r, m, ia, e, de, d2e)
                gam(m,ia) = gam(m,ia) + e*p*sn
             end do
          end do
       end do
    end do
  end subroutine entangler_all

  subroutine entangler_grad(iel, gg, gl)
    integer, intent(in) :: iel
    real(dp), intent(out) :: gg(3,nmode,nent), gl(nmode,nent)
    integer :: j,m,ia
    real(dp) :: s(3), r, rh(3), e, de, d2e, p, ks, sn, cs
    gg = 0.0_dp ; gl = 0.0_dp
    if (.not. use_ent) return
    do j = 1, nelec
       if (j == iel) cycle
       s = rel(:,iel) - rel(:,j) ; call min_image(s)
       r = sqrt(dot_product(s,s))
       if (r >= rcut .or. r < 1.0e-12_dp) cycle
       rh = s/r
       do m = 1, nmode
          p  = dot_product(peps(:,m), s)
          ks = dot_product(pk(:,m), s)
          sn = sin(ks) ; cs = cos(ks)
          do ia = 1, nent
             call eta_f(r, m, ia, e, de, d2e)
             gg(:,m,ia) = gg(:,m,ia) + de*rh*p*sn + e*peps(:,m)*sn          &
                                     + e*p*cs*pk(:,m)
             gl(m,ia) = gl(m,ia) + (d2e + 2.0_dp*de/r)*p*sn                 &
                        - dot_product(pk(:,m),pk(:,m))*e*p*sn               &
                        + 2.0_dp*de*dot_product(peps(:,m),rh)*sn            &
                        + 2.0_dp*de*dot_product(pk(:,m),rh)*cs*p
          end do
       end do
    end do
  end subroutine entangler_grad

  !-------------------------------------------------------------------
  !  One sweep of single-electron drift-diffusion Metropolis moves.
  !  |Psi_T|^2 involves only the Slater-Jastrow part (entangler = phase).
  !-------------------------------------------------------------------
  !  With backflow a single-electron move changes x_j for every j within
  !  the cutoff, so no single-row Sherman-Morrison update exists. We fall
  !  back to symmetric (drift-free) proposals, for which the Metropolis
  !  test needs only |det|: that costs one LU per move, not a full
  !  inverse, and avoids the whole backflow drift algebra in the sampler.
  subroutine sweep_bf()
    integer :: iel, k
    real(dp) :: rold(3), ldnew, dU, arat
    do iel = 1, nelec
       rold = rel(:,iel)
       do k = 1, 3
          rel(k,iel) = rel(k,iel) + sqrt(tau)*grand()
       end do
       dU = jastrow_delta_bf(iel, rold)
       ldnew = bf_logdet()
       arat = exp(2.0_dp*(ldnew - logdet) - 2.0_dp*dU)
       ntry = ntry + 1.0_dp
       if (urand() < min(1.0_dp, arat)) then
          nacc = nacc + 1.0_dp ; logdet = ldnew
       else
          rel(:,iel) = rold
       end if
    end do
    call build_slater()
  end subroutine sweep_bf

  !  Jastrow exponent change when electron iel has ALREADY been moved
  !  (rold holds its previous position).
  function jastrow_delta_bf(iel, rold) result(deltau)
    integer, intent(in) :: iel
    real(dp), intent(in) :: rold(3)
    real(dp) :: deltau, s(3), r, uo, un, duu, d2uu
    integer :: j
    logical :: like
    deltau = 0.0_dp
    do j = 1, nelec
       if (j == iel) cycle
       like = ((iel <= nup) .eqv. (j <= nup))
       s = rold - rel(:,j)      ; call min_image(s)
       r = sqrt(dot_product(s,s)) ; call jas_pair(r, like, uo, duu, d2uu)
       s = rel(:,iel) - rel(:,j); call min_image(s)
       r = sqrt(dot_product(s,s)) ; call jas_pair(r, like, un, duu, d2uu)
       deltau = deltau + (un - uo)
    end do
  end function jastrow_delta_bf

  subroutine sweep()
    integer :: iel, j, k, ns, ii
    complex(dp) :: ratio, row(max(nup,ndn)), sk_(max(nup,ndn))
    real(dp) :: gj(3), lj, v(3), vn(3), rnew(3), dU, tprob, arat, wsq
    complex(dp) :: gs(3), laps
    logical :: acc

    if (use_bf) then
       call sweep_bf() ; return
    end if
    do iel = 1, nelec
       call slater_grad(iel, gs, laps)
       call jastrow_grad(iel, gj, lj)
       v = real(gs,dp) + gj
       call limit_drift(v)

       rnew = rel(:,iel) + tau*v + sqrt(tau)*[grand(),grand(),grand()]

       ! Slater ratio
       if (iel <= nup) then ; ns = nup ; ii = iel
       else                 ; ns = ndn ; ii = iel - nup ; end if
       call orb_row(rnew, ns, row(1:ns))
       ratio = c0
       do j = 1, ns
          if (iel <= nup) then ; ratio = ratio + aup(j,ii)*row(j)
          else                 ; ratio = ratio + adn(j,ii)*row(j) ; end if
       end do

       dU = jastrow_delta(iel, rnew)
       wsq = abs(ratio)**2 * exp(-2.0_dp*dU)

       ! reverse transition probability needs the drift at rnew
       call trial_drift(iel, rnew, ratio, row(1:ns), ns, ii, vn)
       call limit_drift(vn)
       tprob = green_ratio(rel(:,iel), rnew, v, vn)

       arat = wsq*tprob
       ntry = ntry + 1.0_dp
       acc = (urand() < min(1.0_dp, arat))
       if (acc) then
          nacc = nacc + 1.0_dp
          ! Sherman-Morrison update of the inverse
          if (iel <= nup) then
             do k = 1, nup
                sk_(k) = c0
                do j = 1, nup ; sk_(k) = sk_(k) + row(j)*aup(j,k) ; end do
             end do
             do k = 1, nup
                if (k == ii) cycle
                aup(:,k) = aup(:,k) - (sk_(k)/ratio)*aup(:,ii)
             end do
             aup(:,ii) = aup(:,ii)/ratio
             dup(ii,:) = row(1:nup)
          else
             do k = 1, ndn
                sk_(k) = c0
                do j = 1, ndn ; sk_(k) = sk_(k) + row(j)*adn(j,k) ; end do
             end do
             do k = 1, ndn
                if (k == ii) cycle
                adn(:,k) = adn(:,k) - (sk_(k)/ratio)*adn(:,ii)
             end do
             adn(:,ii) = adn(:,ii)/ratio
             ddn(ii,:) = row(1:ndn)
          end if
          rel(:,iel) = rnew
       end if
    end do

    ! periodic refresh against accumulated Sherman-Morrison round-off
    isweep = isweep + 1
    if (mod(isweep, nrefresh) == 0) call build_slater()
  end subroutine sweep

  subroutine limit_drift(v)
    real(dp), intent(inout) :: v(3)
    real(dp) :: vn, vmax
    vn = sqrt(dot_product(v,v))
    vmax = 1.0_dp/sqrt(tau)
    if (vn > vmax) v = v*(vmax/vn)
  end subroutine limit_drift

  subroutine trial_drift(iel, rnew, ratio, row, ns, ii, vn)
    integer, intent(in) :: iel, ns, ii
    real(dp), intent(in) :: rnew(3)
    complex(dp), intent(in) :: ratio, row(ns)
    real(dp), intent(out) :: vn(3)
    integer :: j, jj
    complex(dp) :: g(3), w
    complex(dp) :: dph(3,max(nup,ndn)), d2p(max(nup,ndn)), rw2(max(nup,ndn))
    real(dp) :: s(3), r, u, du, d2u, gj(3)
    logical :: like
    g = c0
    if (vext_on) then
       call orb_gen(rnew, ns, rw2(1:ns), dph(:,1:ns), d2p(1:ns))
       do j = 1, ns
          if (iel <= nup) then ; w = aup(j,ii) ; else ; w = adn(j,ii) ; end if
          g = g + w*dph(:,j)
       end do
    else
       do j = 1, ns
          if (iel <= nup) then ; w = aup(j,ii)*row(j)
          else                 ; w = adn(j,ii)*row(j) ; end if
          g = g + iu*korb(:,j)*w
       end do
    end if
    g = g/ratio
    gj = 0.0_dp
    do jj = 1, nelec
       if (jj == iel) cycle
       s = rnew - rel(:,jj) ; call min_image(s)
       r = sqrt(dot_product(s,s))
       if (r >= rcut .or. r < 1.0e-12_dp) cycle
       like = ((iel <= nup) .eqv. (jj <= nup))
       call jas_pair(r, like, u, du, d2u)
       gj = gj - du*s/r
    end do
    vn = real(g,dp) + gj
  end subroutine trial_drift

  function green_ratio(rold, rnew, vold, vnew) result(t)
    real(dp), intent(in) :: rold(3), rnew(3), vold(3), vnew(3)
    real(dp) :: t, d1(3), d2(3)
    d1 = rold - rnew - tau*vnew        ! reverse move
    d2 = rnew - rold - tau*vold        ! forward move
    t = exp(-(dot_product(d1,d1) - dot_product(d2,d2))/(2.0_dp*tau))
  end function green_ratio

  !-------------------------------------------------------------------
  !  Exact Gaussian heat bath for the photon quadratures:
  !  |Psi_T|^2 is exactly exp(-alpha_m q_m^2) in q, so q_m ~ N(0,1/2a).
  !-------------------------------------------------------------------
  subroutine photon_heatbath()
    integer :: m
    real(dp) :: qold, ldold, ldnew
    if (nmode == 0) return
    !  |Psi_T|^2 is exactly Gaussian in q about qbar_m, so sample the
    !  OFFSET u_m = q_m - qbar_m: its distribution is independent of qbar,
    !  which is what makes E(qbar) an exact quadratic (see local_energy).
    if (kappa_ph /= 0.0_dp) then
       !  |Psi_T|^2 now carries a determinant factor, so the heat bath is
       !  no longer exact. Use an INDEPENDENCE Metropolis move proposing
       !  from the exact Gaussian part: the Gaussian then cancels between
       !  proposal and target and the acceptance ratio is |detD'/detD|^2.
       qold = qph(1) ; ldold = logdet_now()
       qph(1) = qbar(1) + grand()/sqrt(2.0_dp*palpha(1))
       qcur = qph(1)
       ldnew = logdet_now()
       if (urand() < min(1.0_dp, exp(2.0_dp*(ldnew-ldold)))) then
          continue
       else
          qph(1) = qold ; qcur = qold
       end if
       uph(1) = qph(1) - qbar(1)
       call build_slater()
       return
    end if
    do m = 1, nmode
       uph(m) = grand()/sqrt(2.0_dp*palpha(m))
       qph(m) = qbar(m) + uph(m)
       qcur = qph(m)
    end do
  end subroutine photon_heatbath

  !-------------------------------------------------------------------
  !  Complex local energy  E_L = H Psi_T / Psi_T
  !-------------------------------------------------------------------
  !-------------------------------------------------------------------
  !  Complex local energy  E_L = H Psi_T / Psi_T.
  !
  !  Because the entangler is a PURE PHASE, |Psi_T|^2 does not depend on
  !  g_ent, so the variational energy is EXACTLY quadratic in g_ent:
  !
  !        E(g) = <e0> + <e1> g + <e2> g^2 ,   e2 >= 0 pointwise.
  !
  !  We therefore evaluate the three coefficients on every sample and
  !  minimize analytically at the end: g* = -<e1>/(2<e2>).  This is an
  !  exact one-shot line minimization, not a reweighted scan.
  !-------------------------------------------------------------------
  !-------------------------------------------------------------------
  !  Complex local energy  E_L = H Psi_T / Psi_T.
  !
  !  ITEM 1.  The entangler is a PURE PHASE, so |Psi_T|^2 -- and hence
  !  the sampling distribution -- is independent of ALL of its linear
  !  amplitudes g_a.  Writing Gamma_m = sum_a g_a Gamma_m^(a),
  !
  !      E(g) = a0 + b.g + g^T C g ,      C positive semi-definite,
  !
  !  EXACTLY (no reweighting, no linearization).  The optimum is then a
  !  single linear solve  C g = -b/2,  for arbitrarily many parameters.
  !  With nent=1 this reduces to the scalar g* = -b/(2C).
  !-------------------------------------------------------------------
  subroutine local_energy(a0, bvec, cmat, dv, mm, eim, tkin, vpot, epara,   &
                          edia, eph)
    real(dp), intent(out) :: a0, bvec(nent), cmat(nent,nent)
    real(dp), intent(out) :: dv(max(nmode,1)), mm(max(nmode,1),max(nmode,1))
    real(dp), intent(out) :: eim, tkin, vpot, epara, edia, eph
    integer :: iel, m, ia, ib2
    complex(dp) :: gs(3), laps, ac(3), b0
    real(dp) :: gj(3), lj, av(3)
    real(dp), allocatable :: gg(:,:,:), gl(:,:), gam(:,:), gv(:,:)
    real(dp) :: k0, p0, tot_dia, tot_ph, imsum, gsum(3), gtot
    real(dp), allocatable :: pmat(:,:), lvec(:)
    real(dp) :: vm(3), fkr, kr2
    real(dp) :: dummy_init
    complex(dp) :: qt1, qt2, dqL, d2qL, zc
    real(dp) :: pq2acc, q2acc

    allocate(gg(3,max(nmode,1),nent), gl(max(nmode,1),nent))
    allocate(gam(max(nmode,1),nent), gv(3,nent))
    gam = 0.0_dp
    call entangler_all(gam)
    gamsave = gam

    pq2acc = 0.0_dp ; q2acc = 0.0_dp
    allocate(pmat(3,max(nmode,1)), lvec(max(nmode,1)))
    k0 = 0.0_dp ; p0 = 0.0_dp ; tot_dia = 0.0_dp ; imsum = 0.0_dp
    bvec = 0.0_dp ; cmat = 0.0_dp
    dv = 0.0_dp ; mm = 0.0_dp ; lvec = 0.0_dp

    if (use_bf) call bf_slater_derivs()

    do iel = 1, nelec
       call jastrow_grad(iel, gj, lj)
       if (use_bf) then
          ac = bfg(:,iel) + cmplx(gj,0.0_dp,dp)
          b0 = bfl(iel)   + cmplx(lj,0.0_dp,dp)
       else
          call slater_grad(iel, gs, laps)
          ac = gs + cmplx(gj,0.0_dp,dp)
          b0 = laps - dot_product_c(gs,gs) + cmplx(lj,0.0_dp,dp)
       end if

       ! per-basis-function photon-weighted entangler gradient
       gv = 0.0_dp
       if (use_ent) then
          call entangler_grad(iel, gg, gl)
          do ia = 1, nent
             do m = 1, nmode
                gv(:,ia) = gv(:,ia) + qph(m)*gg(:,m,ia)
             end do
          end do
       end if

       k0 = k0 + real(-0.5_dp*(b0 + dot_product_c(ac,ac)), dp)
       imsum = imsum + aimag(-0.5_dp*(b0 + dot_product_c(ac,ac)))

       if (nmode > 0) then
          call afield(rel(:,iel), qph, av)
          p0 = p0 + aimag(dot_product_c(cmplx(av,0.0_dp,dp), ac))
          imsum = imsum - real(dot_product_c(cmplx(av,0.0_dp,dp),ac),dp)
          tot_dia = tot_dia + dot_product(av,av)/2.0_dp
       end if

       do ia = 1, nent
          bvec(ia) = bvec(ia)                                               &
               + aimag(dot_product_c(ac, cmplx(gv(:,ia),0.0_dp,dp)))
          if (nmode > 0) bvec(ia) = bvec(ia) + dot_product(av,gv(:,ia))
          do ib2 = 1, nent
             cmat(ia,ib2) = cmat(ia,ib2)                                    &
                  + 0.5_dp*dot_product(gv(:,ia),gv(:,ib2))
          end do
       end do

       ! ---- quadratic form in the photon displacement qbar ----------
       !  P_{m,i} = (1/c) grad_i Gamma_m - V_m(r_i)/c, with
       !  V_m(r) = c*lam_m f_m(k_m.r) eps_m, so that
       !     linear   coeff  l_m   = sum_i Im( A0_i . P_{m,i} )
       !     quadratic coeff Q_mn  = sum_i (1/2) P_m.P_n + (1/2) w_m^2 d_mn
       !  Q is a Gram matrix plus a positive diagonal, hence positive
       !  definite: the solve for qbar can never fail.
       do m = 1, nmode
          vm = plam(m)*peps(:,m)          ! A is uniform: f(k.r) = 1
          pmat(:,m) = vm                  ! quadratic form is (1/2)|G + A|^2
          if (use_ent) then
             do ia = 1, nent
                pmat(:,m) = pmat(:,m) + gent(ia)*gg(:,m,ia)
             end do
          end if
          lvec(m) = lvec(m)                                                 &
               + aimag(dot_product_c(ac, cmplx(pmat(:,m),0.0_dp,dp)))
       end do
       do m = 1, nmode
          do ib2 = 1, nmode
             mm(m,ib2) = mm(m,ib2)                                          &
                  + 0.5_dp*dot_product(pmat(:,m),pmat(:,ib2))
          end do
       end do
    end do

    do m = 1, nmode
       mm(m,m) = mm(m,m) + 0.5_dp*pom(m)**2
    end do
    !  D_m = <l_m> EXACTLY.  Expanding E_L(qbar+u) also produces a term
    !  2 sum_n Q_mn u_n, but l and Q depend only on R while u is an
    !  independent zero-mean Gaussian, so <Q_mn u_n> = 0 identically.
    !  Including it would add nothing but variance -- and that variance
    !  is fatal here: it puts qbar at a spurious nonzero value, which
    !  RAISES the energy (E is quadratic with its minimum at qbar*) and
    !  destroys the exact dipole benchmark.
    do m = 1, nmode
       dv(m) = lvec(m)
    end do

    vpot = ewald_energy(rel)
    do iel = 1, nelec
       vpot = vpot + vext_of(rel(:,iel))
    end do

    tot_ph = 0.0_dp
    call slater_q_traces(qt1, qt2)
    qt1r = qt1 ; qt2r = qt2           ! kappa-free, kept for param_derivs
    do m = 1, nmode
       if (kappa_ph /= 0.0_dp .and. m == 1) then
          dqL  = cmplx(-palpha(m)*uph(m),0.0_dp,dp) + kappa_ph*qt1
          d2qL = cmplx(-palpha(m),0.0_dp,dp) - kappa_ph**2*qt2
          zc   = -0.5_dp*(d2qL + dqL*dqL)                                   &
                 + cmplx(0.5_dp*pom(m)**2*qph(m)**2,0.0_dp,dp)
          !  <p_q^2> = Re[ -d2(lnPsi)/dq2 - (d(lnPsi)/dq)^2 ] and <q^2>
          !  must now be SAMPLED: the determinant factor makes |Psi|^2
          !  non-Gaussian in q, so the closed-form squeezed-vacuum
          !  occupation no longer applies.
          pq2acc = real(-d2qL - dqL*dqL, dp)
          q2acc  = qph(m)**2
          tot_ph = tot_ph + real(zc,dp)
          imsum  = imsum  + aimag(zc)
          cycle
       end if
       tot_ph = tot_ph + 0.5_dp*palpha(m)                                   &
                       - 0.5_dp*palpha(m)**2*uph(m)**2                      &
                       + 0.5_dp*pom(m)**2*qph(m)**2
       do ia = 1, nent
          do ib2 = 1, nent
             cmat(ia,ib2) = cmat(ia,ib2)                                    &
                  + 0.5_dp*gam(m,ia)*gam(m,ib2)
          end do
       end do
       gtot = 0.0_dp
       do ia = 1, nent ; gtot = gtot + gent(ia)*gam(m,ia) ; end do
       imsum = imsum + palpha(m)*uph(m)*gtot
    end do

    if (kappa_ph /= 0.0_dp .and. nmode > 0) then
       sum_q2  = sum_q2  + q2acc
       sum_pq2 = sum_pq2 + pq2acc
       n_q2    = n_q2 + 1.0_dp
    end if
    a0  = k0 + p0 + tot_dia + tot_ph + vpot
    eim = imsum

    ! component breakdown at the current amplitudes
    gsum = 0.0_dp
    tkin  = k0
    epara = p0
    do ia = 1, nent
       epara = epara + gent(ia)*(-0.0_dp)
    end do
    edia  = tot_dia
    eph   = tot_ph
    deallocate(gg,gl,gam,gv,pmat,lvec)
  end subroutine local_energy

  pure function dot_product_c(a,b) result(s)
    complex(dp), intent(in) :: a(3), b(3)
    complex(dp) :: s
    s = a(1)*b(1) + a(2)*b(2) + a(3)*b(3)   ! NO conjugation
  end function dot_product_c

  !-------------------------------------------------------------------
  subroutine accumulate_gr()
    integer :: i,j,ib_
    real(dp) :: s(3), r
    do i = 1, nelec-1
       do j = i+1, nelec
          s = rel(:,i) - rel(:,j) ; call min_image(s)
          r = sqrt(dot_product(s,s))
          if (r >= rcut) cycle
          ib_ = int(r/dr_gr) + 1
          if (ib_ >= 1 .and. ib_ <= nbins_gr) gr(ib_) = gr(ib_) + 2.0_dp
       end do
    end do
  end subroutine accumulate_gr

  subroutine accumulate_sk()
    integer :: ig, i
    real(dp) :: gr_
    complex(dp) :: rho
    do ig = 1, nvec_g
       rho = c0
       do i = 1, nelec
          gr_ = dot_product(gvec(:,ig), rel(:,i))
          rho = rho + cmplx(cos(gr_), sin(gr_), dp)
       end do
       sk(ig) = sk(ig) + real(rho*conjg(rho),dp)/real(nelec,dp)
    end do
  end subroutine accumulate_sk

  !-------------------------------------------------------------------
  !  Photon occupation <n_m> = <a^dag a>.
  !
  !  With Psi_T Gaussian in q times a pure phase,
  !     <q_m^2>   = 1/(2 alpha_m)                                  (exact)
  !     <p_qm^2>  = alpha_m/2 + g^2 <Gamma1_m^2>/c^2               (exact + MC)
  !  so
  !     <n_m> = 1/4 (w/a + a/w - 2)  +  g^2 <Gamma1_m^2>/(2 w c^2).
  !
  !  The first piece is ANALYTIC and carries no noise at all; only the
  !  entangler piece is sampled.  Estimating <n_m> from the raw
  !  alpha - alpha^2 q^2 form instead throws away that exactness and
  !  gives an estimator with O(1) variance per sample.
  !-------------------------------------------------------------------
  subroutine accumulate_nph()
    integer :: m
    do m = 1, nmode
       sumgam2(m) = sumgam2(m) + dot_product(gent,gamsave(m,:))**2
    end do
  end subroutine accumulate_nph

  pure function nph_of(m, gval, g2mean) result(y)
    integer,  intent(in) :: m
    real(dp), intent(in) :: gval, g2mean
    real(dp) :: y, ana
    ana = 0.25_dp*(pom(m)/palpha(m) + palpha(m)/pom(m) - 2.0_dp)
    y   = ana + gval**2*g2mean/(2.0_dp*pom(m))
  end function nph_of

  !-------------------------------------------------------------------
  subroutine report()
    real(dp) :: em, ev, ee, s1, s2
    integer :: ib_
    em = sum_e/nbtot/nelec
    s1 = 0.0_dp ; s2 = 0.0_dp
    if (ntwist > 1) then
       ! TABC: the relevant variance is the twist-to-twist scatter, which
       ! already contains the within-twist statistical noise.
       do ib_ = 1, ntwist
          s1 = s1 + twiste(ib_) ; s2 = s2 + twiste(ib_)**2
       end do
       ev = s2/ntwist - (s1/ntwist)**2
       ee = sqrt(max(ev,0.0_dp)/real(ntwist-1,dp))
       em = s1/ntwist
    else
       do ib_ = 1, nbtot
          s1 = s1 + blocke(ib_) ; s2 = s2 + blocke(ib_)**2
       end do
       ev = s2/nbtot - (s1/nbtot)**2
       ee = sqrt(max(ev,0.0_dp)/real(nbtot-1,dp))
    end if

    write(*,'(a)') '#'
    write(*,'(a)') '# ---------------- RESULTS (per electron) -----------'
    if (ntwist > 1) then
       write(*,'(a,i0,a)') '#  (twist-averaged over ', ntwist, ' twists)'
    end if
    write(*,'(a,f14.7,a,f12.7)') '#  E/N      = ', em, '  +/- ', ee
    write(*,'(a,f14.7)') '#  Var(E_L) = ', sum_e2/nbtot - (sum_e/nbtot)**2
    write(*,'(a,f14.7)') '#  T/N      = ', sum_t/nbtot/nelec
    write(*,'(a,f14.7)') '#  V/N      = ', sum_v/nbtot/nelec
    write(*,'(a,f14.7)') '#  Epara/N  = ', sum_pa/nbtot/nelec
    write(*,'(a,f14.7)') '#  Edia/N   = ', sum_di/nbtot/nelec
    write(*,'(a,f14.7)') '#  Eph/N    = ', sum_ph/nbtot/nelec
    s1 = 0.0_dp ; s2 = 0.0_dp
    do ib_ = 1, nbtot
       s1 = s1 + blocki(ib_) ; s2 = s2 + blocki(ib_)**2
    end do
    s2 = sqrt(max(s2/nbtot-(s1/nbtot)**2,0.0_dp)/real(nbtot-1,dp))
    write(*,'(a,es13.4,a,es11.3,a,f6.2,a)') '#  <Im E_L> = ',               &
         sum_im/nbtot/nelec, ' +/- ', s2, '   (',                         &
         abs(sum_im/nbtot/nelec)/max(s2,1.0e-300_dp), ' sigma)'
    !  PAIRING CHECK. E and its product-state reference E_CS must have
    !  IDENTICAL variational freedom. kappa_ph /= 0 silently disables
    !  opt_qbar, so a reference run with kappa_ph = 0 would keep qbar
    !  ACTIVE and be handed a freedom the measurement lacks -- worth
    !  ~2.6 mHa/electron at finite twist, enough to flip the sign of E_c.
    write(*,'(a,l2,a,f8.4,a,i0)') '#  PAIRING: opt_qbar =', opt_qbar,       &
         '   kappa_ph =', kappa_ph, '   ntwist = ', ntwist
    write(*,'(a)') '#  (these must MATCH between an E run and its E_CS run)'
    write(*,'(a,f14.7,a,f9.4,a)') '#  accept   = ', nacc/max(ntry,1.0_dp), &
         '   (tau = ', tau, ')'
    if (nacc/max(ntry,1.0_dp) > 0.95_dp) write(*,'(a)')                     &
         '#  WARNING: acceptance > 0.95 -- tau is too small; samples are'// &
         ' highly correlated'
    if (nacc/max(ntry,1.0_dp) < 0.25_dp) write(*,'(a)')                     &
         '#  WARNING: acceptance < 0.25 -- tau is too large'
    if (nmode > 0) then
       ! The bare field zero point sum_m w_m/2 is a large additive constant
       ! carried by H.  Quote the matter-relevant part with it removed.
       ev = 0.5_dp*sum(pom(1:nmode))
       write(*,'(a,f14.7)') '#  bare field zero point sum w/2 = ', ev
       write(*,'(a,f14.7,a,f12.7)') '#  (E - sum w/2)/N = ',                &
            em - ev/nelec, '  +/- ', ee
    end if

    ! exact one-shot line minimization over the entangler amplitude
    if (use_ent .and. opt_ent) call entangler_optimum()

    ! exact dipole-limit benchmark
    if (trim(photon) == 'cavity' .and. .not. vext_on                        &
        .and. kappa_ph == 0.0_dp) then
       call dipole_check()
    else if (trim(photon) == 'cavity') then
       write(*,'(a)') '#'
       write(*,'(a)') '#  (closed-form photon benchmark not applicable:'
       write(*,'(a)') '#   with v_ext or dressed orbitals the photon is no'
       write(*,'(a)') '#   longer in the squeezed vacuum, so Edia+Eph is'
       write(*,'(a)') '#   EXPECTED to exceed sum(omega_tilde)/2.)'
    end if

    if (do_pt .and. vext_on) then
       write(*,'(a)') '#'
       write(*,'(a)') '#  PERTURBATION THEORY (PT_wtilde, Weber Eq. 4)'
       write(*,'(a,es15.6)') '#   E_c,el-ph /N (PT) = ', ptsum/ntwist/nelec
    end if
    if (nmode > 0 .and. opt_qbar) then
       write(*,'(a)') '#'
       write(*,'(a)') '#  COHERENT DISPLACEMENT  <A> /= 0  (toroidal FSE)'
       write(*,'(a,es14.5)') '#   rms qbar (twist-averaged) = ', qbsum/ntwist
       write(*,'(a,4es13.4)') '#   qbar (last twist, first modes) = ',      &
            qbar(1:min(nmode,4))
       if (qbsum/ntwist < 1.0e-10_dp) write(*,'(a)')                        &
            '#   -> zero, as symmetry requires at zero twist (sum k_n = 0)'
    end if
    if (nmode > 0) call photon_report()
  end subroutine report

  !-------------------------------------------------------------------
  subroutine photon_report()
    integer :: m, iu_
    real(dp) :: g2m, nm, ntot, nana, nent_, gval, gstar, a1_, a2_
    real(dp) :: kx

    gval = 1.0_dp ; gstar = 1.0_dp ; a1_ = 0.0_dp ; a2_ = 0.0_dp

    write(*,'(a)') '#'
    write(*,'(a)') '# ---------------- PHOTON OCCUPATION ---------------'
    write(*,'(a,es13.5)') '#  coupling lambda = ', plam(1)
    write(*,'(a)') '#   m    |k|      omega      alpha     <n>_gauss'//     &
                   '   <n>_ent      <n_m>'
    ntot = 0.0_dp
    open(newunit=iu_, file='nph.dat', status='replace')
    write(iu_,'(a)') '#  m   |k|   omega   alpha   n_gauss   n_ent   n_tot'
    do m = 1, nmode
       g2m  = sumgam2(m)/nsampl
       nana = 0.25_dp*(pom(m)/palpha(m) + palpha(m)/pom(m) - 2.0_dp)
       nent_ = g2m/(2.0_dp*pom(m))
       nm   = nana + nent_
       if (kappa_ph /= 0.0_dp .and. n_q2 > 0.0_dp .and. m == 1) then
          !  sampled moments (dressed orbitals): <n> = (w<q^2> + <p^2>/w - 1)/2
          nm    = 0.5_dp*(pom(m)*sum_q2/n_q2                                &
                        + (sum_pq2/n_q2)/pom(m) - 1.0_dp)
          nent_ = nm - nana
       end if
       ntot = ntot + nm
       kx   = sqrt(dot_product(pk(:,m),pk(:,m)))
       if (m <= 16) write(*,'(a,i4,6f12.6)') '# ', m, kx, pom(m),           &
            palpha(m), nana, nent_, nm
       write(iu_,'(i5,6es16.7)') m, kx, pom(m), palpha(m), nana, nent_, nm
    end do
    close(iu_)
    if (nmode > 16) write(*,'(a,i0,a)') '#  ... (', nmode-16,              &
         ' further modes written to nph.dat)'
    write(*,'(a,f14.7)') '#  TOTAL <N_ph>        = ', ntot
    write(*,'(a,f14.7)') '#  <N_ph> per electron = ', ntot/nelec
    write(*,'(a)') '#  (the Gaussian column is ANALYTIC and noise-free;'
    write(*,'(a)') '#   only the entangler column is sampled)'

  end subroutine photon_report

  !-------------------------------------------------------------------
  !  ITEM 1: exact optimization of the entangler amplitudes.
  !  Solve  C g = -b/2  (C symmetric positive semi-definite).
  !-------------------------------------------------------------------
  subroutine entangler_optimum()
    real(dp) :: a0_, b_(nent), c_(nent,nent), gnew(nent), gain
    real(dp) :: eold, enew, tr
    integer  :: ia, ib2
    a0_ = sum_c0/nsampl ; b_ = bacc/nsampl ; c_ = cacc/nsampl
    write(*,'(a)') '#'
    write(*,'(a,i0,a)') '#  ENTANGLER: exact quadratic solve, ', nent,      &
         ' basis function(s)'
    ! Tikhonov regularization proportional to the trace, for safety
    tr = 0.0_dp
    do ia = 1, nent ; tr = tr + c_(ia,ia) ; end do
    do ia = 1, nent
       c_(ia,ia) = c_(ia,ia) + 1.0e-10_dp*max(tr/nent,1.0e-30_dp)
    end do
    call solve_sym(nent, c_, -0.5_dp*b_, gnew)
    eold = a0_ + dot_product(gent,b_) + dot_product(gent,matmul(c_,gent))
    enew = a0_ + dot_product(gnew,b_) + dot_product(gnew,matmul(c_,gnew))
    gain = enew - eold
    do ia = 1, nent
       write(*,'(a,i3,a,es14.6,a,es14.6)') '#    g(',ia,') : ', gent(ia),   &
            '  ->', gnew(ia)
    end do
    write(*,'(a,es14.5)') '#    energy gain / N = ', gain/nelec
    write(*,'(a,f14.7)')  '#    E(g*)/N         = ', enew/nelec
    gent = gnew
    ib2 = 0
  end subroutine entangler_optimum

  !--- small symmetric linear solve (Gauss-Jordan, partial pivoting) ---
  subroutine solve_sym(n, a, rhs, x)
    integer, intent(in) :: n
    real(dp), intent(in) :: a(n,n), rhs(n)
    real(dp), intent(out) :: x(n)
    real(dp) :: w(n,n+1), big, t, piv, f
    integer :: i,j,k,ip
    w(:,1:n) = a ; w(:,n+1) = rhs
    do k = 1, n
       big = 0.0_dp ; ip = k
       do i = k, n
          if (abs(w(i,k)) > big) then ; big = abs(w(i,k)) ; ip = i ; end if
       end do
       if (big < 1.0e-300_dp) then ; x = 0.0_dp ; return ; end if
       if (ip /= k) then
          do j = 1, n+1
             t = w(k,j) ; w(k,j) = w(ip,j) ; w(ip,j) = t
          end do
       end if
       piv = w(k,k) ; w(k,:) = w(k,:)/piv
       do i = 1, n
          if (i == k) cycle
          f = w(i,k)
          if (abs(f) > 0.0_dp) w(i,:) = w(i,:) - f*w(k,:)
       end do
    end do
    x = w(:,n+1)
  end subroutine solve_sym

  subroutine dipole_check()
    real(dp) :: zpt, shift, wt
    integer :: m
    zpt = 0.0_dp ; shift = 0.0_dp
    do m = 1, nmode
       wt    = sqrt(pom(m)**2 + real(nelec,dp)*plam(m)**2)
       zpt   = zpt   + 0.5_dp*wt
       shift = shift + 0.5_dp*(wt - pom(m))
    end do
    write(*,'(a)') '#'
    write(*,'(a)') '#  EXACT long-wavelength benchmarks'
    write(*,'(a,f16.10)') '#   analytic  sum_m wtilde/2   = ', zpt
    write(*,'(a,f16.10)') '#   measured  Edia + Eph       = ',              &
         (sum_di+sum_ph)/nbtot
    write(*,'(a,f16.10)') '#   -> polariton shift sum (wt-w)/2 = ', shift
    write(*,'(a)') '#   (must agree to machine precision: with alpha_m ='
    write(*,'(a)') '#    sqrt(omega_c^2+N lambda_c^2) the q-dependence cancels)'
    write(*,'(a,es14.5)') '#   Epara (must be 0 at zero twist) = ',         &
         sum_pa/nbtot
  end subroutine dipole_check

  !-------------------------------------------------------------------
  !  Light-matter correlation energy  E_c,el-ph = E - E_CS.
  !  Error from PAIRED block differences: the two stages share a seed, so
  !  the difference is far better determined than either energy alone.
  !-------------------------------------------------------------------
  subroutine ecs_report()
    real(dp) :: d1, d2, dm, de, dbl
    integer  :: ib_
    d1 = 0.0_dp ; d2 = 0.0_dp
    do ib_ = 1, nbtot
       dbl = stage_bl(ib_,1) - stage_bl(ib_,2)
       d1 = d1 + dbl ; d2 = d2 + dbl**2
    end do
    dm = d1/nbtot
    de = sqrt(max(d2/nbtot - dm**2, 0.0_dp)/real(nbtot-1,dp))
    write(*,'(a)') '#'
    write(*,'(a)') '# ========= LIGHT-MATTER CORRELATION ENERGY ========='
    write(*,'(a,f14.7,a,f11.7)') '#   E     (correlated)    /N = ',          &
         stage_e(1), ' +/- ', stage_err(1)
    write(*,'(a,f14.7,a,f11.7)') '#   E_CS  (product state) /N = ',          &
         stage_e(2), ' +/- ', stage_err(2)
    write(*,'(a,es14.5,a,es11.3)') '#   E_c,el-ph           /N = ', dm,      &
         ' +/- ', de
    write(*,'(a)') '#   (paired-block difference; both stages share a seed'
    write(*,'(a)') '#    and twist sequence, so this is correlated sampling)'
    !  E(g) - E(0) = b.g + g^T C g is negative only at the optimum. The
    !  g actually used in production comes from the (noisy) optimization
    !  pass, so a small positive value is a statistics artifact, not an
    !  error. Warn only when it is significant.
    if (dm > 2.0_dp*de) then
       write(*,'(a)') '#   WARNING: significantly positive -- the entangler'
       write(*,'(a)') '#   cannot raise E at its optimum. Increase nopt_blocks.'
    else if (abs(dm) < 2.0_dp*de) then
       write(*,'(a)') '#   consistent with zero at this resolution'
       write(*,'(a)') '#   (compare the variational optimum printed above:'
       write(*,'(a)') '#    that bound is negative by construction)'
    end if
  end subroutine ecs_report

  !-------------------------------------------------------------------
  !  Weak-coupling perturbation theory at the RENORMALIZED frequency,
  !  PT_wtilde  [Weber et al., PRL 135, 126901 (2025), Eq. (4)]:
  !
  !    E_c,el-ph = - sum_pol  lambda_c^2/(2 wt)
  !                  sum_{n occ, m unocc} 2 |<m|eps.p|n>|^2/(wt + e_m - e_n)
  !
  !  with wt = sqrt(omega_c^2 + N lambda_c^2) and the factor 2 for spin.
  !  p is diagonal in the plane-wave basis, so
  !     <m|eps.p|n> = sum_G conj(c_Gm) (eps.k_G) c_Gn .
  !  At v_ext = 0 the eigenvectors ARE plane waves, this is diagonal, and
  !  E_PT vanishes identically -- the exact product-state result.
  !-------------------------------------------------------------------
  function pt_energy() result(ept)
    real(dp) :: ept, wt, dE, acc
    complex(dp) :: mel
    integer :: n_, m_, g_, ip, ic, gs_
    ept = 0.0_dp
    if (.not. vext_on .or. nmode == 0) return
    wt = sqrt(omega_c**2 + real(nelec,dp)*lambda_c**2)
    do ip = 1, nmode
       acc = 0.0_dp
       do n_ = 1, norb                     ! occupied
          ic = orb_cos(n_)
          do m_ = norb+1, nbasis           ! unoccupied
             !  <m|eps.p|n> = 0 unless m and n share a coset
             if (orb_cos(m_) /= ic) cycle
             mel = c0
             do gs_ = 1, cos_nb(ic)
                g_ = cos_bas(gs_,ic)
                mel = mel + conjg(corb(g_,m_))                              &
                     *cmplx(dot_product(peps(:,ip), kbas(:,g_)),0.0_dp,dp)  &
                     *corb(g_,n_)
             end do
             dE = eall(m_) - eall(n_)
             acc = acc + 2.0_dp*real(mel*conjg(mel),dp)/(wt + dE)
          end do
       end do
       ept = ept - lambda_c**2/(2.0_dp*wt)*acc
    end do
  end function pt_energy

  !  One correlated-sampling measurement. el0 is the local energy already
  !  evaluated at kappa = 0 on this configuration.
  subroutine corr_measure(el0)
    real(dp), intent(in) :: el0
    real(dp) :: ld0, ldk, w, a0k, bk(nent), ck(nent,nent)
    real(dp) :: dk(max(nmode,1)), mk(max(nmode,1),max(nmode,1))
    real(dp) :: eik, t_,v_,p_,d_,h_, elk, sq2, spq2, snq
    integer  :: ik
    ld0 = logdet_now()
    kappa_ph = kappa_run
    call build_slater()             ! aup/adn at kappa_run, current q
    ldk = logdet_now()
    call local_energy(a0k, bk, ck, dk, mk, eik, t_,v_,p_,d_,h_)
    elk = a0k
    w = exp(2.0_dp*(ldk - ld0))
    !  kappa grid on the SAME configuration (common random numbers).
    !  local_energy also feeds the sampled photon moments (sum_q2 etc.);
    !  keep those for kappa_run only.
    sq2 = sum_q2 ; spq2 = sum_pq2 ; snq = n_q2
    do ik = 1, nkappa
       kappa_ph = ck_grid(ik)
       call build_slater()
       ldk = logdet_now()
       call local_energy(a0k, bk, ck, dk, mk, eik, t_,v_,p_,d_,h_)
       ck_w(ik)   = ck_w(ik)   + exp(2.0_dp*(ldk - ld0))
       ck_w2(ik)  = ck_w2(ik)  + exp(4.0_dp*(ldk - ld0))
       ck_wE(ik)  = ck_wE(ik)  + exp(2.0_dp*(ldk - ld0))*a0k
       ck_bw(ik)  = ck_bw(ik)  + exp(2.0_dp*(ldk - ld0))
       ck_bwE(ik) = ck_bwE(ik) + exp(2.0_dp*(ldk - ld0))*a0k
    end do
    sum_q2 = sq2 ; sum_pq2 = spq2 ; n_q2 = snq
    kappa_ph = 0.0_dp
    call build_slater()
    cs_w  = cs_w  + w
    cs_w2 = cs_w2 + w*w
    cs_wE = cs_wE + w*elk
    cs_E0 = cs_E0 + el0
    cs_n  = cs_n  + 1.0_dp
    cs_bw  = cs_bw  + w
    cs_bwE = cs_bwE + w*elk
    cs_bE0 = cs_bE0 + el0
    cs_bn  = cs_bn  + 1.0_dp
  end subroutine corr_measure

  function autocorr_se(x, n) result(se)
    real(dp), intent(in) :: x(:)
    integer, intent(in) :: n
    real(dp) :: se, mu, var, cov, rho, g
    integer :: k, kmax
    if (n <= 1) then
       se = 0.0_dp
       return
    end if
    mu = sum(x(1:n))/real(n,dp)
    var = sum((x(1:n)-mu)**2)/real(n-1,dp)
    if (var <= 1.0e-300_dp) then
       se = 0.0_dp
       return
    end if
    g = 1.0_dp
    kmax = min(n-1, max(2,n/2))
    do k = 1, kmax
       cov = sum((x(1:n-k)-mu)*(x(1+k:n)-mu))/real(n-k,dp)
       rho = cov/max(var,1.0e-300_dp)
       if (rho <= 0.0_dp) exit
       g = g + 2.0_dp*rho
       if (g > real(n,dp)) exit
    end do
    se = sqrt(max(var*g/real(n,dp),0.0_dp))
  end function autocorr_se

  subroutine corr_report()
    real(dp) :: ecs, e, ec, s1, s2, err, staterr, twerr
    real(dp) :: q2v, wtv, predw, ess, essr
    integer :: ib_
    if (cs_nT < 1.0_dp) return
    ecs = cs_E0T/cs_nT
    e   = cs_wET/cs_wT
    ec  = e - ecs
    s1 = 0.0_dp ; s2 = 0.0_dp
    do ib_ = 1, cs_nb
       s1 = s1 + cs_bl(ib_) ; s2 = s2 + cs_bl(ib_)**2
    end do
    twerr = 0.0_dp
    if (cs_nb > 1) twerr = sqrt(max(s2/cs_nb-(s1/cs_nb)**2,0.0_dp) &
                              /real(cs_nb-1,dp))
    staterr = 0.0_dp
    if (cs_nb > 0) staterr = sqrt(sum(cs_twise(1:cs_nb)**2))/real(cs_nb,dp)
    if (cs_nb == 1) then
       err = staterr
    else
       err = sqrt(staterr**2 + twerr**2)
    end if
    write(*,'(a)') '#'
    write(*,'(a)') '# ===== CORRELATED-SAMPLING E_c (single run, paired) ====='
    write(*,'(a,f14.7)')  '#   E_CS /N (kappa=0)   = ', ecs/nelec
    write(*,'(a,f14.7)')  '#   E    /N (kappa=k*)  = ', e/nelec
    write(*,'(a,es14.5,a,es11.3,a,f6.1,a)') '#   E_c,el-ph /N        = ',   &
         ec/nelec, ' +/- ', err, '   (', abs(ec/nelec)/max(err,1.0e-99_dp),  &
         ' sigma)'
    write(*,'(a,i0)') '#   twists used         = ', cs_nb
    write(*,'(a,es14.5)') '#   paired statistical SE = ', staterr
    if (cs_nb > 1) write(*,'(a,es14.5)') '#   twist dispersion SE   = ', twerr
    write(*,'(a)') '#   ntwist=1: autocorrelation-aware paired block error.'
    write(*,'(a)') '#   ntwist>1: displayed +/- combines paired statistical and twist dispersion.'
    write(*,'(a)') '#   Independent seeds remain required for final production uncertainty.'
    write(*,'(a,f10.5)')  '#   mean reweight <w>   = ', cs_wT/cs_nT
    ess = cs_wT**2/max(cs_w2T,1.0e-300_dp)
    essr = ess/max(cs_nT,1.0_dp)
    write(*,'(a,es14.5)') '#   reweight ESS         = ', ess
    write(*,'(a,f10.5)')  '#   ESS / N               = ', essr
    if (essr < ess_min_ratio) write(*,'(a,f10.5,a)') '#   WARNING: ESS/N = ', essr, &
         ' below configured threshold; direct sampling is recommended.'
    if (nkappa > 0) call kappa_scan_report(ecs, ec/nelec)
    call density_q2(peps(:,1), q2v)
    if (q2v > 0.0_dp) then
       wtv = sqrt(omega_c**2 + real(nelec,dp)*lambda_c**2)
       !  Weber et al. Eq. (5):  E_c ~ -Q^2 / (c1 + c2 rho^(2/D) Vc wt/(N eps^2))
       !  with lambda_c^2 = eps^2/Vc this is  -Q^2/(c1 + c2 n^(2/3) wt/(N lam^2))
       predw = -q2v/(4.672_dp + 63.73_dp*dens**(2.0_dp/3.0_dp)*wtv          &
               /(real(nelec,dp)*lambda_c**2))
       write(*,'(a)') '#'
       write(*,'(a,es14.5)') '#   Q^2 = <|eps.grad n|^2>/<n^2> = ', q2v
       write(*,'(a,es14.5)') '#   formal 2D Weber Eq.(5) value   = ', predw
       write(*,'(a,f10.4)')  '#   ratio  3D VMC / 2D Weber form = ',          &
            (ec/nelec)/max(abs(predw),1.0e-99_dp)*sign(1.0_dp,predw)
       write(*,'(a)') '#   (Weber et al. fitted c1,c2 to a 2D electron gas; their'
       write(*,'(a)') '#    coefficients are therefore not expected to transfer numerically to 3D.'
       write(*,'(a)') '#    Use this only as a functional-form diagnostic; fit'
       write(*,'(a)') '#    independent c1,c2 to the present 3D data instead; this'
       write(*,'(a)') '#    is the physically meaningful 3D functional test.)'
       !  Machine-readable line for the fit. The functional linearizes:
       !      -Q^2/E_c = c1 + c2 * S,   S = n^(2/3) wt / (N lambda_c^2)
       !  so a straight line in S tests the FORM and its intercept/slope
       !  give the constants.
       write(*,'(a,6es16.7)') '#FIT ', vext_v, lambda_c, q2v,               &
            dens**(2.0_dp/3.0_dp)*wtv/(real(nelec,dp)*lambda_c**2),         &
            ec/nelec, err
    end if
    if (abs(ec/nelec) < 2.0_dp*err) write(*,'(a)')                           &
         '#   NOT RESOLVED at 2 sigma -- raise nblocks or ntwist.'
    if (ec > 0.0_dp) write(*,'(a)') '#   WARNING: positive -- '//            &
         'kappa cannot raise E at its optimum.'
    if (abs(cs_wT/cs_nT - 1.0_dp) > 0.5_dp) write(*,'(a)')                     &
         '#   WARNING: <w> far from 1; reweighting is strained.'
  end subroutine corr_report

  !-------------------------------------------------------------------
  !  Multi-kappa report: E_c(kappa) on the grid, weighted fit to
  !  b kappa + c kappa^2 (the ansatz is the product state at kappa = 0, so
  !  the curve passes through the origin), and the minimum
  !      kappa* = -b/(2c),   E_c* = -b^2/(4c).
  !  Errors: per grid point as in corr_report (paired autocorrelation-aware
  !  block error, plus twist dispersion for ntwist > 1); for kappa* and
  !  E_c*, leave-one-block-out jackknife over all blocks, inflated by the
  !  autocorrelation factor of the grid point nearest kappa*.
  !-------------------------------------------------------------------
  subroutine kappa_scan_report(ecs, ec_run)
    real(dp), intent(in) :: ecs, ec_run
    real(dp) :: eck(nkappa), errk(nkappa), wk(nkappa), essk(nkappa)
    real(dp) :: s1, s2, staterr, twerr, r1, r2, b, c
    real(dp) :: kstar, estar, ebar(nkappa), ejk(nkappa), th1(20000), th2(20000)
    real(dp) :: m1, m2, se1, se2, g, senaive, seac, xk
    integer  :: ik, ib_, j, nb, knear
    logical  :: okfit

    write(*,'(a)') '#'
    write(*,'(a)') '# ===== MULTI-KAPPA CORRELATED ESTIMATOR (same configurations) ====='
    write(*,'(a)') '#    kappa        E_c/N          +/-        ESS/N     <w>'
    do ik = 1, nkappa
       eck(ik) = (ck_wET(ik)/ck_wT(ik) - ecs)/nelec
       s1 = 0.0_dp ; s2 = 0.0_dp
       do ib_ = 1, cs_nb
          s1 = s1 + ck_bl(ib_,ik) ; s2 = s2 + ck_bl(ib_,ik)**2
       end do
       twerr = 0.0_dp
       if (cs_nb > 1) twerr = sqrt(max(s2/cs_nb-(s1/cs_nb)**2,0.0_dp)/real(cs_nb-1,dp))
       staterr = 0.0_dp
       if (cs_nb > 0) staterr = sqrt(sum(ck_twise(1:cs_nb,ik)**2))/real(cs_nb,dp)
       if (cs_nb == 1) then ; errk(ik) = staterr
       else                 ; errk(ik) = sqrt(staterr**2 + twerr**2) ; end if
       essk(ik) = ck_wT(ik)**2/max(ck_w2T(ik),1.0e-300_dp)/max(cs_nT,1.0_dp)
       write(*,'(a,f8.4,es16.6,es12.3,f10.5,f9.4)') '# ', ck_grid(ik), eck(ik), &
            errk(ik), essk(ik), ck_wT(ik)/cs_nT
       write(*,'(a,f10.5,3es16.7)') '#KSCAN ', ck_grid(ik), eck(ik), errk(ik), essk(ik)
    end do

    ! ---- weighted fit  E_c = b k + c k^2 ----
    do ik = 1, nkappa
       if (errk(ik) > 0.0_dp) then ; wk(ik) = 1.0_dp/errk(ik)**2
       else                         ; wk(ik) = 1.0_dp ; end if
    end do
    call fit_parab(eck, wk, b, c, okfit)
    if (.not. okfit .or. nkappa < 2) then
       write(*,'(a)') '#   (fewer than 2 grid points or singular fit: no kappa* reported)'
       return
    end if
    if (c <= 0.0_dp) then
       write(*,'(a,2es13.4)') '#   WARNING: fitted curvature c <= 0 (b, c =', b, c
       write(*,'(a)') '#   no minimum inside the ansatz; widen/shift the kappa grid.'
       return
    end if
    kstar = -b/(2.0_dp*c) ; estar = -b*b/(4.0_dp*c)

    ! ---- jackknife over blocks (block means of the ratio estimator) ----
    nb = ck_gnb ; se1 = 0.0_dp ; se2 = 0.0_dp ; g = 1.0_dp
    if (nb >= 3) then
       do ik = 1, nkappa ; ebar(ik) = sum(ck_ball(1:nb,ik))/real(nb,dp) ; end do
       do j = 1, nb
          do ik = 1, nkappa
             ejk(ik) = (ebar(ik)*real(nb,dp) - ck_ball(j,ik))/real(nb-1,dp)
          end do
          call fit_parab(ejk, wk, r1, r2, okfit)
          if (.not. okfit .or. r2 <= 0.0_dp) then
             th1(j) = kstar ; th2(j) = estar
          else
             th1(j) = -r1/(2.0_dp*r2) ; th2(j) = -r1*r1/(4.0_dp*r2)
          end if
       end do
       m1 = sum(th1(1:nb))/nb ; m2 = sum(th2(1:nb))/nb
       se1 = sqrt(real(nb-1,dp)/real(nb,dp)*sum((th1(1:nb)-m1)**2))
       se2 = sqrt(real(nb-1,dp)/real(nb,dp)*sum((th2(1:nb)-m2)**2))
       ! autocorrelation inflation from the grid point nearest kappa*
       knear = 1
       do ik = 2, nkappa
          if (abs(ck_grid(ik)-kstar) < abs(ck_grid(knear)-kstar)) knear = ik
       end do
       xk = sum((ck_ball(1:nb,knear)-ebar(knear))**2)/real(nb-1,dp)
       senaive = sqrt(xk/real(nb,dp))
       seac    = autocorr_se(ck_ball(1:nb,knear), nb)
       if (senaive > 0.0_dp) g = max(1.0_dp, (seac/senaive)**2)
       se1 = se1*sqrt(g) ; se2 = se2*sqrt(g)
    end if

    write(*,'(a)') '#'
    write(*,'(a,2es14.5)')  '#   fit  E_c/N = b k + c k^2 :  b, c = ', b, c
    write(*,'(a,f10.4,a,f8.4)') '#   kappa*              = ', kstar, ' +/-', se1
    write(*,'(a,es14.5,a,es11.3)') '#   E_c,el-ph /N (kappa*) = ', estar, ' +/- ', se2
    write(*,'(a,f8.4,a,f8.4)') '#   E_c(kappa_run)/E_c(kappa*) = ', ec_run/estar, &
         '   (parabola predicts', kappa_run*(2.0_dp*kstar-kappa_run)/kstar**2, ')'
    write(*,'(a,i0,a,f6.2,a)') '#   (jackknife over ', nb, ' blocks, autocorrelation factor g = ', g, ')'
    if (kstar < ck_grid(1) .or. kstar > ck_grid(nkappa)) write(*,'(a)') &
         '#   WARNING: kappa* lies outside the grid -- extrapolated; shift the grid.'
    write(*,'(a,5es16.7)') '#KOPT ', kstar, se1, estar, se2, g
  end subroutine kappa_scan_report

  !  weighted least squares for  y = b k + c k^2  on the kappa grid
  subroutine fit_parab(y, w, b, c, ok)
    real(dp), intent(in)  :: y(nkappa), w(nkappa)
    real(dp), intent(out) :: b, c
    logical,  intent(out) :: ok
    real(dp) :: a11, a12, a22, r1, r2, det, k
    integer  :: ik
    a11 = 0.0_dp ; a12 = 0.0_dp ; a22 = 0.0_dp ; r1 = 0.0_dp ; r2 = 0.0_dp
    do ik = 1, nkappa
       k = ck_grid(ik)
       a11 = a11 + w(ik)*k**2 ; a12 = a12 + w(ik)*k**3 ; a22 = a22 + w(ik)*k**4
       r1  = r1  + w(ik)*k*y(ik) ; r2 = r2 + w(ik)*k**2*y(ik)
    end do
    det = a11*a22 - a12*a12
    ok = (abs(det) > 1.0e-300_dp*max(a11*a22,1.0e-300_dp))
    b = 0.0_dp ; c = 0.0_dp
    if (.not. ok) return
    b = ( a22*r1 - a12*r2)/det
    c = (-a12*r1 + a11*r2)/det
  end subroutine fit_parab

  subroutine write_gr()
    integer :: i, iu_
    real(dp) :: r, vol, ideal
    open(newunit=iu_, file='gr.dat', status='replace')
    write(iu_,'(a)') '# r    g(r)'
    do i = 1, nbins_gr
       r = (real(i,dp)-0.5_dp)*dr_gr
       vol = fourpi/3.0_dp*(((real(i,dp))*dr_gr)**3 -                       &
             ((real(i,dp)-1.0_dp)*dr_gr)**3)
       ideal = dens*vol*real(nelec,dp)
       write(iu_,'(2es16.7)') r, gr(i)/(nsampl*ideal)
    end do
    close(iu_)
  end subroutine write_gr

  subroutine write_sk()
    integer :: ig, iu_
    real(dp) :: k
    open(newunit=iu_, file='sk.dat', status='replace')
    write(iu_,'(a)') '# k    S(k)'
    do ig = 1, nvec_g
       k = sqrt(dot_product(gvec(:,ig),gvec(:,ig)))
       write(iu_,'(2es16.7)') k, sk(ig)/nsampl
    end do
    close(iu_)
  end subroutine write_sk

  !===================================================================
  !  ITEM 3: BACKFLOW
  !
  !  x_i = r_i + sum_{j/=i} eta(r_ij) s_ij ,   s_ij = r_i - r_j
  !
  !  Jacobian  J_ik^{ab} = d x_i^a / d r_k^b :
  !     k/=i :  -[ eta'(r) s^a s^b / r + eta(r) delta_ab ]
  !     k==i :   delta_ab + sum_{j/=i}[ eta'(r) s^a s^b/r + eta delta_ab ]
  !  Divergence  sum_b dJ_ik^{ab}/dr_k^b = s^a [ eta'' + 4 eta'/r ]
  !  (same expression for both cases, summed over j when k==i).
  !===================================================================
  subroutine refresh_response()
    real(dp) :: wt
    if (.not. vext_on .or. nmode == 0) return
    wt = sqrt(omega_c**2 + real(nelec,dp)*lambda_c**2)
    call build_response(peps(:,1), lambda_c, wt)
    call build_response2(peps(:,1), lambda_c, wt)
  end subroutine refresh_response

  !  log|det D| at the current coordinates and photon coordinate
  function logdet_now() result(ld)
    real(dp) :: ld
    complex(dp) :: mu(nup,nup), md(ndn,ndn), rw(max(nup,ndn))
    integer :: i
    call build_xbf()
    do i = 1, nup
       call orb_row(xbf(:,i), nup, rw(1:nup)) ; mu(i,:) = rw(1:nup)
    end do
    do i = 1, ndn
       call orb_row(xbf(:,nup+i), ndn, rw(1:ndn)) ; md(i,:) = rw(1:ndn)
    end do
    ld = zlogabsdet(nup,mu) + zlogabsdet(ndn,md)
  end function logdet_now

  !  Traces needed for d/dq and d2/dq2 of ln D with dressed orbitals.
  !  D is LINEAR in q, so  d(lnD)/dq = Tr(M),  d2(lnD)/dq2 = -Tr(M^2),
  !  with M = D^-1 D'.
  subroutine slater_q_traces(t1, t2)
    complex(dp), intent(out) :: t1, t2
    complex(dp) :: dp1(max(nup,ndn)), mm(max(nup,ndn),max(nup,ndn))
    complex(dp) :: dmat(max(nup,ndn),max(nup,ndn))
    integer :: i,j,k,ns
    !  Returns the kappa-FREE traces  t1 = Tr(D^-1 R),  t2 = Tr((D^-1 R)^2)
    !  where R(i,j) = sum_G resp(G,j) exp(i k_G . r_i).  Then
    !      d(lnD)/dq      = kappa * t1
    !      d2(lnD)/dq2    = -kappa^2 * t2
    !      d(lnD)/dkappa  = q * t1        <- the SR log-derivative
    t1 = c0 ; t2 = c0
    if (.not. vext_on .or. nmode == 0) return
    ! --- up block ---
    ns = nup
    do i = 1, ns
       call orb_dq(xbf(:,i), ns, dp1(1:ns))
       dmat(i,1:ns) = dp1(1:ns)
    end do
    mm = c0
    do j = 1, ns ; do k = 1, ns
       do i = 1, ns ; mm(j,k) = mm(j,k) + aup(j,i)*dmat(i,k) ; end do
    end do ; end do
    do j = 1, ns ; t1 = t1 + mm(j,j) ; end do
    do j = 1, ns ; do k = 1, ns ; t2 = t2 + mm(j,k)*mm(k,j) ; end do ; end do
    ! --- down block ---
    ns = ndn
    do i = 1, ns
       call orb_dq(xbf(:,nup+i), ns, dp1(1:ns))
       dmat(i,1:ns) = dp1(1:ns)
    end do
    mm = c0
    do j = 1, ns ; do k = 1, ns
       do i = 1, ns ; mm(j,k) = mm(j,k) + adn(j,i)*dmat(i,k) ; end do
    end do ; end do
    do j = 1, ns ; t1 = t1 + mm(j,j) ; end do
    do j = 1, ns ; do k = 1, ns ; t2 = t2 + mm(j,k)*mm(k,j) ; end do ; end do
  end subroutine slater_q_traces

  subroutine build_xbf()
    integer :: i,j
    real(dp) :: s(3), r, e, de, d2e
    if (.not. use_bf) then
       xbf = rel ; return
    end if
    xbf = rel
    do i = 1, nelec-1
       do j = i+1, nelec
          s = rel(:,i) - rel(:,j) ; call min_image(s)
          r = sqrt(dot_product(s,s))
          if (r >= rcut .or. r < 1.0e-12_dp) cycle
          call eta_bf(r, e, de, d2e)
          xbf(:,i) = xbf(:,i) + e*s
          xbf(:,j) = xbf(:,j) - e*s
       end do
    end do
  end subroutine build_xbf

  !--- Jacobian block and its divergence for the pair (i,k) ----------
  pure subroutine bf_jac(i, k, jac, divj)
    integer, intent(in) :: i, k
    real(dp), intent(out) :: jac(3,3), divj(3)
    integer :: j, a, b
    real(dp) :: s(3), r, e, de, d2e
    jac = 0.0_dp ; divj = 0.0_dp
    if (i == k) then
       do a = 1, 3 ; jac(a,a) = 1.0_dp ; end do
       do j = 1, nelec
          if (j == i) cycle
          s = rel(:,i) - rel(:,j)
          do a = 1, 3 ; s(a) = s(a) - boxl*anint(s(a)/boxl) ; end do
          r = sqrt(dot_product(s,s))
          if (r >= rcut .or. r < 1.0e-12_dp) cycle
          call eta_bf(r, e, de, d2e)
          do a = 1, 3
             do b = 1, 3
                jac(a,b) = jac(a,b) + de*s(a)*s(b)/r
             end do
             jac(a,a) = jac(a,a) + 0.0_dp
             divj(a) = divj(a) + s(a)*(d2e + 4.0_dp*de/r)
          end do
          do a = 1, 3 ; jac(a,a) = jac(a,a) + e ; end do
       end do
    else
       s = rel(:,i) - rel(:,k)
       do a = 1, 3 ; s(a) = s(a) - boxl*anint(s(a)/boxl) ; end do
       r = sqrt(dot_product(s,s))
       if (r >= rcut .or. r < 1.0e-12_dp) return
       call eta_bf(r, e, de, d2e)
       do a = 1, 3
          do b = 1, 3
             jac(a,b) = -de*s(a)*s(b)/r
          end do
          jac(a,a) = jac(a,a) - e
          divj(a) = s(a)*(d2e + 4.0_dp*de/r)
       end do
    end if
  end subroutine bf_jac

  !--- grad_k ln D and lap_k ln D for all k, with backflow ------------
  subroutine bf_slater_derivs()
    integer :: i,k,l,j,a,b,g, ns, ii, ll
    complex(dp) :: row(max(nup,ndn)), mvec(3,nelec), hess(3,3,nelec)
    complex(dp) :: dphb(3,max(nup,ndn)), hsb(3,3,max(nup,ndn))
    complex(dp) :: dm, acc
    real(dp) :: jik(3,3), dik(3), jlk(3,3), dlk(3)
    complex(dp) :: w

    ! W(a,l,i) = sum_j Ainv(j,l) phi_{j,a}(x_i)   (within a spin block)
    wmat = c0 ; mvec = c0 ; hess = c0
    do i = 1, nelec
       if (i <= nup) then ; ns = nup ; ii = i ; else ; ns = ndn ; ii = i-nup ; end if
       if (vext_on) then
          call orb_hess(xbf(:,i), ns, row(1:ns), dphb(:,1:ns), hsb(:,:,1:ns))
       else
          call orb_row(xbf(:,i), ns, row(1:ns))
       end if
       do l = 1, nelec
          if ((l <= nup) .neqv. (i <= nup)) cycle
          if (l <= nup) then ; ll = l ; else ; ll = l-nup ; end if
          do j = 1, ns
             if (i <= nup) then ; w = aup(j,ll) ; else ; w = adn(j,ll) ; end if
             if (vext_on) then
                wmat(:,l,i) = wmat(:,l,i) + w*dphb(:,j)
             else
                wmat(:,l,i) = wmat(:,l,i) + iu*korb(:,j)*(w*row(j))
             end if
          end do
       end do
       do j = 1, ns
          if (i <= nup) then ; w = aup(j,ii) ; else ; w = adn(j,ii) ; end if
          if (vext_on) then
             mvec(:,i) = mvec(:,i) + w*dphb(:,j)
             hess(:,:,i) = hess(:,:,i) + w*hsb(:,:,j)
          else
             mvec(:,i) = mvec(:,i) + iu*korb(:,j)*(w*row(j))
             do a = 1, 3
                do b = 1, 3
                   hess(a,b,i) = hess(a,b,i)                                 &
                        - korb(a,j)*korb(b,j)*(w*row(j))
                end do
             end do
          end if
       end do
    end do

    bfg = c0 ; bfl = c0
    do k = 1, nelec
       ! gradient
       do i = 1, nelec
          call bf_jac(i, k, jik, dik)
          if (all(jik == 0.0_dp)) cycle
          do b = 1, 3
             do a = 1, 3
                bfg(b,k) = bfg(b,k) + mvec(a,i)*jik(a,b)
             end do
          end do
          do a = 1, 3
             bfl(k) = bfl(k) + mvec(a,i)*dik(a)
          end do
       end do
       ! Laplacian: sum_b sum_{i,l} (dM_i^a/dx_l^g) J_lk^{gb} J_ik^{ab}
       do i = 1, nelec
          call bf_jac(i, k, jik, dik)
          if (all(jik == 0.0_dp)) cycle
          do l = 1, nelec
             if ((l <= nup) .neqv. (i <= nup)) cycle
             call bf_jac(l, k, jlk, dlk)
             if (all(jlk == 0.0_dp)) cycle
             do a = 1, 3
                do g = 1, 3
                   dm = -wmat(a,l,i)*wmat(g,i,l)
                   if (i == l) dm = dm + hess(a,g,i)
                   acc = c0
                   do b = 1, 3
                      acc = acc + jlk(g,b)*jik(a,b)
                   end do
                   bfl(k) = bfl(k) + dm*acc
                end do
             end do
          end do
       end do
    end do
  end subroutine bf_slater_derivs

  !===================================================================
  !  Parameter log-derivatives  O_p = d ln Psi / d p
  !===================================================================
  subroutine param_derivs()
    integer :: i,j,ip,iq,is,idx
    real(dp) :: s(3), r, t, dt, d2t, b, db, d2b, dx(3)
    complex(dp) :: mv(3)
    logical :: like
    opar = c0
    ! ---- Jastrow: O_p = -sum_{pairs} T_p(r_ij)   (Psi ~ exp(-U)) ----
    do i = 1, nelec-1
       do j = i+1, nelec
          s = rel(:,i) - rel(:,j) ; call min_image(s)
          r = sqrt(dot_product(s,s))
          if (r >= rcut) cycle
          like = ((i <= nup) .eqv. (j <= nup))
          if (like) then ; is = 1 ; else ; is = 2 ; end if
          if (.not. opt_jas) cycle
          do ip = 1, njas_act
             call jas_basis(r, ip, t, dt, d2t)
             idx = (is-1)*njas_act + ip
             opar(idx) = opar(idx) - t
          end do
       end do
    end do
    ! ---- backflow: O_q = sum_i M_i . dx_i/dd_q ----
    if (use_bf) then
       do i = 1, nelec
          mv = wmat(:,i,i)
          do iq = 1, nbf_act
             dx = 0.0_dp
             do j = 1, nelec
                if (j == i) cycle
                s = rel(:,i) - rel(:,j) ; call min_image(s)
                r = sqrt(dot_product(s,s))
                if (r >= rcut .or. r < 1.0e-12_dp) cycle
                call bf_basis(r, iq, b, db, d2b)
                dx = dx + b*s
             end do
             idx = 2*njas_act + iq
             opar(idx) = opar(idx) + dot_product_c(mv, cmplx(dx,0.0_dp,dp))
          end do
       end do
    end if
    ! ---- kappa: O_kappa = d lnD/d kappa = q * Tr(D^-1 R) ----
    if (opt_kappa) then
       idx = 2*njas_act + nbf_act + 1
       opar(idx) = qph(1)*qt1r
    end if
  end subroutine param_derivs

  subroutine run_selftest()
    real(dp) :: e1, e2, i1, i2, t1,v1,p1,d1,h1, bb(nent), cc(nent,nent)
    real(dp) :: sav(nbf)
    logical  :: sav_bf
    integer  :: it
    write(*,'(a)') '#'
    write(*,'(a)') '# SELF-TEST: backflow(dbf=0) vs direct path'
    write(*,'(a)') '#   config      E_direct         E_backflow        |diff|'
    sav_bf = use_bf ; sav = dbf ; dbf = 0.0_dp
    do it = 1, 3
       do i = 1, nelec
          rel(:,i) = [urand(),urand(),urand()]*boxl
       end do
       call photon_heatbath()
       use_bf = .false. ; call build_slater()
       call local_energy(e1, bb, cc, dvec, mmat, i1, t1,v1,p1,d1,h1)
       use_bf = .true.  ; call build_slater()
       call local_energy(e2, bb, cc, dvec, mmat, i2, t1,v1,p1,d1,h1)
       write(*,'(a,i5,3es18.9)') '# ', it, e1, e2, abs(e1-e2)
    end do
    use_bf = sav_bf ; dbf = sav
    call build_slater()
  end subroutine run_selftest

  !-------------------------------------------------------------------
  !  One optimization pass: short VMC accumulating the SR quantities.
  !  The entangler amplitudes are re-solved exactly each pass (item 1),
  !  since that costs nothing extra.
  !-------------------------------------------------------------------
  subroutine opt_pass()
    integer :: ib_, is_, id_, ip, iq
    real(dp) :: eloc, eim_, tt_, vv_, pa_, di_, ph_, ns_
    real(dp) :: a0_, b_(nent), c_(nent,nent), tr
    real(dp) :: bacc_(nent), cacc_(nent,nent), gnew(nent)
    sr_o = 0.0_dp ; sr_oe = 0.0_dp ; sr_oo = 0.0_dp ; sr_e = 0.0_dp
    sr_oim = 0.0_dp ; sr_eim = 0.0_dp
    bacc_ = 0.0_dp ; cacc_ = 0.0_dp ; ns_ = 0.0_dp
    dacc = 0.0_dp ; macc = 0.0_dp
    do is_ = 1, 200
       call sweep() ; call photon_heatbath()
    end do
    do ib_ = 1, nopt_blocks
       do is_ = 1, nsteps
          do id_ = 1, ndecorr
             call sweep() ; call photon_heatbath()
          end do
          call local_energy(a0_, b_, c_, dvec, mmat, eim_, tt_, vv_,   &
                            pa_, di_, ph_)
          eloc = a0_ + dot_product(gent,b_)                                 &
                     + dot_product(gent, matmul(c_,gent))
          call param_derivs()
          do ip = 1, npar
             sr_o(ip)   = sr_o(ip)   + real(opar(ip),dp)
             sr_oim(ip) = sr_oim(ip) + aimag(opar(ip))
             sr_oe(ip)  = sr_oe(ip)  + real(opar(ip),dp)*eloc              &
                                     + aimag(opar(ip))*eim_
             do iq = 1, npar
                sr_oo(ip,iq) = sr_oo(ip,iq)                                 &
                     + real(conjg(opar(ip))*opar(iq),dp)
             end do
          end do
          sr_e = sr_e + eloc ; sr_eim = sr_eim + eim_
          bacc_ = bacc_ + b_ ; cacc_ = cacc_ + c_
          dacc = dacc + dvec ; macc = macc + mmat
          ns_ = ns_ + 1.0_dp
       end do
    end do
    sr_o = sr_o/ns_ ; sr_oe = sr_oe/ns_ ; sr_oo = sr_oo/ns_
    sr_oim = sr_oim/ns_ ; sr_eim = sr_eim/ns_
    sr_e = sr_e/ns_
    if (use_ent .and. opt_ent) then
       c_ = cacc_/ns_ ; b_ = bacc_/ns_
       tr = 0.0_dp
       do ip = 1, nent ; tr = tr + c_(ip,ip) ; end do
       do ip = 1, nent
          c_(ip,ip) = c_(ip,ip) + 1.0e-10_dp*max(tr/nent,1.0e-30_dp)
       end do
       call solve_sym(nent, c_, -0.5_dp*b_, gnew)
       gent = gnew
    end if
    if (nmode > 0 .and. opt_qbar) call qbar_solve(ns_)
  end subroutine opt_pass

  !-------------------------------------------------------------------
  !  Exact solve for the coherent photon displacement.
  !
  !  Writing q_m = qbar_m + u_m, the OFFSET distribution is independent
  !  of qbar, and every term of H is at most quadratic in q.  Hence
  !      E(qbar) = const + D.qbar + qbar^T M qbar   EXACTLY,
  !  with M = <sum_i (1/2) P_m.P_n> + (1/2) w_m^2 d_mn positive definite
  !  (a Gram matrix plus a positive diagonal).  So qbar* = -M^-1 D / 2.
  !
  !  At zero twist sum_n k_n = 0 makes D vanish and qbar* = 0 by symmetry.
  !  At finite twist D /= 0 and the displacement is REAL: this is the
  !  toroidal magnetic finite-size effect of Weber et al., PRL 135,
  !  126901 (2025).  Forcing qbar = 0 there is simply wrong.
  !-------------------------------------------------------------------
  !  Short pass that accumulates only the qbar quadratic form and solves.
  !  Two sweeps of solve/resample: the form itself depends weakly on qbar
  !  through the entangler, so one iteration is enough in practice.
  subroutine qbar_pass()
    integer :: it_, is_, id_
    real(dp) :: a0_, b_(nent), c_(nent,nent), e_, t_,v_,p_,d_,h_, ns_
    do it_ = 1, 2
       dacc = 0.0_dp ; macc = 0.0_dp ; ns_ = 0.0_dp
       do is_ = 1, 150
          do id_ = 1, ndecorr
             call sweep() ; call photon_heatbath()
          end do
          call local_energy(a0_, b_, c_, dvec, mmat, e_, t_,v_,p_,d_,h_)
          dacc = dacc + dvec ; macc = macc + mmat
          ns_ = ns_ + 1.0_dp
       end do
       call qbar_solve(ns_)
    end do
  end subroutine qbar_pass

  subroutine qbar_solve(ns_)
    real(dp), intent(in) :: ns_
    real(dp) :: dd(nmode), mmx(nmode,nmode), qnew(nmode), tr
    integer :: m
    dd = dacc(1:nmode)/ns_ ; mmx = macc(1:nmode,1:nmode)/ns_
    tr = 0.0_dp
    do m = 1, nmode ; tr = tr + mmx(m,m) ; end do
    do m = 1, nmode
       mmx(m,m) = mmx(m,m) + 1.0e-12_dp*max(tr/nmode,1.0e-30_dp)
    end do
    call solve_sym(nmode, mmx, -0.5_dp*dd, qnew)
    qbar(1:nmode) = qnew
  end subroutine qbar_solve

  !===================================================================
  !  Stochastic reconfiguration update
  !     g_p = 2 Re[<O_p* E_L> - <O_p>* <E_L>]
  !     S_pq = Re[<O_p* O_q> - <O_p>*<O_q>]
  !     solve (S + eps I) d = -g ,   p <- p + sr_step * d
  !===================================================================
  subroutine sr_update(iter)
    integer, intent(in) :: iter
    real(dp) :: gvec(npar), smat(npar,npar), dpar(npar), tr, gn
    real(dp) :: dmin_sr, dmax_sr, ratio_sr, eps_try_sr
    integer :: ip, iq, idx
    do ip = 1, npar
       gvec(ip) = 2.0_dp*(sr_oe(ip) - sr_o(ip)*sr_e - sr_oim(ip)*sr_eim)
       do iq = 1, npar
          smat(ip,iq) = sr_oo(ip,iq) - sr_o(ip)*sr_o(iq)                    &
                                     - sr_oim(ip)*sr_oim(iq)
       end do
    end do
    tr = 0.0_dp
    do ip = 1, npar ; tr = tr + smat(ip,ip) ; end do
    tr = max(tr/npar, 1.0e-30_dp)
    if (adaptive_sr .and. npar > 1) then
       dmin_sr = huge(1.0_dp) ; dmax_sr = 0.0_dp
       do ip = 1, npar
          dmin_sr = min(dmin_sr, max(abs(smat(ip,ip)),1.0e-30_dp))
          dmax_sr = max(dmax_sr, abs(smat(ip,ip)))
       end do
       ratio_sr = dmax_sr/dmin_sr
       eps_try_sr = sr_eps*min(max(1.0_dp, sqrt(ratio_sr)/100.0_dp),100.0_dp)
       eps_try_sr = min(max(eps_try_sr,sr_eps_min),sr_eps_max)
    else
       eps_try_sr = min(max(sr_eps,sr_eps_min),sr_eps_max)
    end if
    do ip = 1, npar ; smat(ip,ip) = smat(ip,ip) + eps_try_sr*tr ; end do
    call solve_sym(npar, smat, -gvec, dpar)
    ! trust region: cap the actual parameter displacement
    dpar = sr_step*dpar
    gn = sqrt(dot_product(dpar,dpar))
    if (gn > sr_maxstep) dpar = dpar*(sr_maxstep/gn)
    sr_par = sr_par + dpar
    do ip = 1, njas_act
       cjas(ip,1) = sr_par(ip)
       cjas(ip,2) = sr_par(njas_act+ip)
    end do
    do iq = 1, nbf_act
       dbf(iq) = sr_par(2*njas_act+iq)
    end do
    if (opt_kappa) kappa_ph = kap0 + sr_par(2*njas_act+nbf_act+1)
    idx = iter
  end subroutine sr_update

  !===================================================================
  !  ALTERNATIVE ANSATZ: explicit Fock expansion (velocity gauge)
  !
  !      Psi(R,q) = Phi_0(R) sum_n c_n g_n(R) chi_n(q)
  !      Phi_0 = det[psi] e^{-U},   g_n = G_n/det[psi]
  !
  !  g_n is the coefficient of s^n in det[psi + s rho]/det[psi], obtained
  !  by evaluating the determinant at npts = nup+ndn+1 values of s and
  !  inverting the Vandermonde matrix (exact: the ratio is a polynomial
  !  of exactly that degree).
  !
  !  chi_n are eigenfunctions of the RENORMALIZED oscillator
  !  wtilde = sqrt(omega_c^2 + N lambda_c^2). That choice absorbs the
  !  diamagnetic A^2 term exactly, leaving H tridiagonal in photon
  !  number, so the expansion converges in 2-3 terms instead of ~20:
  !
  !    H_mn = [T_e + V + v_ext + wtilde(n+1/2)] d_mn
  !         + lambda_c q_mn (eps.P) ,   q_{n,n+1} = sqrt((n+1)/(2 wtilde))
  !
  !  The photon integrals are analytic, so q never enters the Monte
  !  Carlo. The c_n are linear, so the optimum is the generalized
  !  eigenproblem H c = E S c -- solved exactly, no gradient descent.
  !===================================================================
  !  Jastrow exponent U(R) (Psi ~ e^{-U})
  function jastrow_total() result(uu)
    real(dp) :: uu, sv(3), r, u, du, d2u
    integer :: i,j
    logical :: like
    uu = 0.0_dp
    do i = 1, nelec-1
       do j = i+1, nelec
          sv = rel(:,i) - rel(:,j) ; call min_image(sv)
          r = sqrt(dot_product(sv,sv))
          if (r >= rcut) cycle
          like = ((i <= nup) .eqv. (j <= nup))
          call jas_pair(r, like, u, du, d2u)
          uu = uu + u
       end do
    end do
  end function jastrow_total

  !  a_i = grad_i ln Phi_0 , b_i = lap_i ln Phi_0  with Phi_0 = det[psi] e^{-U}
  subroutine fock_logderiv(iel, ai, bi)
    integer, intent(in) :: iel
    complex(dp), intent(out) :: ai(3), bi
    real(dp) :: gj(3), lj
    call jastrow_grad(iel, gj, lj)
    ai = g0store(:,iel) + cmplx(gj,0.0_dp,dp)
    bi = l0store(iel)   + cmplx(lj,0.0_dp,dp)
  end subroutine fock_logderiv

  !  g_n and its R-derivatives, from det[psi + s rho] at npts values of s
  subroutine fock_amplitudes(iwin, ngm, npts, spts, vinv, gn, dgn, d2gn)
    integer,  intent(in)  :: iwin, ngm, npts
    real(dp), intent(in)  :: spts(npts), vinv(npts,npts)
    complex(dp), intent(out) :: gn(0:ngm), dgn(3,0:ngm,nelec)
    complex(dp), intent(out) :: d2gn(0:ngm,nelec)
    complex(dp) :: dets(npts), gk(3,nelec,npts), lk(nelec,npts)
    complex(dp) :: rk, drk(3), d2rk, gs(3), laps, dg(3)
    integer :: k, n, i, k0
    iwin_cur = iwin
    k0 = (npts+1)/2                       ! spts(k0) = 0
    do k = 1, npts
       qcur = spts(k)
       call build_slater()
       dets(k) = zdet(nup,dup)*zdet(ndn,ddn)
       do i = 1, nelec
          call slater_grad(i, gs, laps)
          gk(:,i,k) = gs
          lk(i,k)   = laps - dot_product_c(gs,gs)
       end do
    end do
    logdet0 = log(max(abs(dets(k0)),1.0e-300_dp))
    g0store(:,1:nelec) = gk(:,1:nelec,k0)
    l0store(1:nelec)   = lk(1:nelec,k0)
    gn = c0 ; dgn = c0 ; d2gn = c0
    do k = 1, npts
       rk = dets(k)/dets(k0)
       do n = 0, min(ngm,npts-1)
          gn(n) = gn(n) + vinv(n+1,k)*rk
       end do
       do i = 1, nelec
          dg   = gk(:,i,k) - gk(:,i,k0)
          drk  = rk*dg
          d2rk = rk*(dot_product_c(dg,dg) + lk(i,k) - lk(i,k0))
          do n = 0, min(ngm,npts-1)
             dgn(:,n,i) = dgn(:,n,i) + vinv(n+1,k)*drk
             d2gn(n,i)  = d2gn(n,i)  + vinv(n+1,k)*d2rk
          end do
       end do
    end do
    qcur = spts(k0)
    call build_slater()
  end subroutine fock_amplitudes

  subroutine fock_driver()
    integer :: npts, k, n, m, i, it, ib_, is_, id_, info
    real(dp), allocatable :: vand(:,:)
    complex(dp), allocatable :: gn(:), dgn(:,:,:), d2gn(:,:)
    complex(dp), allocatable :: hm(:,:), sm(:,:), hacc(:,:), sacc(:,:)
    complex(dp), allocatable :: hacc2(:,:), sacc2(:,:), hb(:,:), sb(:,:)
    complex(dp) :: qnum, qden
    integer :: nbft, ia, ngmax
    integer, allocatable :: nphl(:), kidx(:)
    complex(dp), allocatable :: gv(:), dgv(:,:,:), d2gv(:,:)
    complex(dp), allocatable :: hsave(:,:)
    complex(dp), allocatable :: work(:)
    real(dp), allocatable :: rwork(:), ev(:), sev(:)
    complex(dp), allocatable :: xmat(:,:), hp(:,:), cp(:)
    integer :: nkeep
    real(dp), parameter :: s_tol = 1.0e-6_dp
    real(dp) :: wt, wold, wnew, rold(3), esum, e2sum, ns_, blk(1000)
    real(dp) :: emean, evar, rat1
    real(dp), allocatable :: eiter(:)
    real(dp) :: vpot, qmn
    complex(dp) :: tn, pn, num, rho, ai(3), bi, an, atmp(3)
    integer :: nb_, nacc_, ntry_

    if (nup /= ndn) then
       write(*,'(a)') '# ERROR: fock ansatz assumes nup = ndn' ; stop 1
    end if
    use_r2 = (nfock >= 2)
    call refresh_response()                  ! rebuild with resp2 active
    npts = nup + ndn + 1
    if (use_r2) npts = 2*(nup + ndn) + 1     ! det is now degree 2*norb in s
    !  Basis: G_k (x) chi_k, electronic order locked to photon number.
    !
    !  A PRODUCT basis (k and n independent, so that e.g. G_2 chi_0 is
    !  included) was tried and FAILED: S becomes block-diagonal in n with
    !  repeated Gram blocks, c solved on one sample half blows up in a
    !  direction that is not null in the other, and the split-sample
    !  quotient violates the variational bound (0.3006 vs exact 0.3604 at
    !  lambda_c = 1). It would need far stronger regularization than the
    !  present s_tol, and is NOT simply a matter of enlarging the basis.
    nbft = 1
    if (nfock >= 1) nbft = 1 + nwin
    if (nfock >= 2) nbft = nbft + 1
    allocate(nphl(0:nbft-1), kidx(0:nbft-1))
    allocate(gv(0:nbft-1), dgv(3,0:nbft-1,nelec), d2gv(0:nbft-1,nelec))
    nphl(0) = 0 ; kidx(0) = 0
    do n = 1, nbft-1 ; nphl(n) = 1 ; kidx(n) = 1 ; end do
    if (nfock >= 2) then
       nphl(nbft-1) = 2 ; kidx(nbft-1) = 2
    end if
    nb_ = nbft
    fnpts = npts
    allocate(fspts(npts), vand(npts,npts), fvinv(npts,npts))
    do k = 1, npts
       fspts(k) = -1.0_dp + 2.0_dp*real(k-1,dp)/real(npts-1,dp)
    end do
    do k = 1, npts
       do n = 1, npts ; vand(k,n) = fspts(k)**(n-1) ; end do
    end do
    call rinv(npts, vand, fvinv)

    ngmax = max(nfock,2)
    allocate(gn(0:ngmax), dgn(3,0:ngmax,nelec), d2gn(0:ngmax,nelec))
    allocate(fcf(0:nbft-1), hm(0:nbft-1,0:nbft-1), sm(0:nbft-1,0:nbft-1))
    allocate(hacc(0:nbft-1,0:nbft-1), sacc(0:nbft-1,0:nbft-1))
    allocate(hacc2(0:nbft-1,0:nbft-1), sacc2(0:nbft-1,0:nbft-1))
    allocate(hb(0:nbft-1,0:nbft-1), sb(0:nbft-1,0:nbft-1))
    allocate(hsave(0:nbft-1,0:nbft-1))
    allocate(work(4*nb_), rwork(3*nb_), ev(nb_), sev(nb_))
    allocate(eiter(nfock_iter))

    wt = sqrt(omega_c**2 + real(nelec,dp)*lambda_c**2)
    fcf = c0 ; fcf(0) = c1          ! start from the product state
    kappa_ph = 1.0_dp             ! orb_gen dressing amplitude = s

    write(*,'(a)') '#'
    write(*,'(a,i0,a)') '# ===== FOCK-EXPANSION ANSATZ (nfock = ', nfock, ') ====='
    write(*,'(a,f12.6)') '#   wtilde (renormalized) = ', wt
    write(*,'(a,i0)')    '#   Vandermonde points    = ', npts
    write(*,'(a)') '#   pass   E/N (split-sample)      c_1/c_0'

    do it = 1, nfock_iter
       hacc = c0 ; sacc = c0 ; hacc2 = c0 ; sacc2 = c0 ; esum = 0.0_dp ; e2sum = 0.0_dp ; ns_ = 0.0_dp
       nacc_ = 0 ; ntry_ = 0
       call fock_weight(wold)
       do is_ = 1, nequil + nblocks*nsteps*ndecorr
          ! --- Metropolis sweep on R only (photon integrated out) ---
          do i = 1, nelec
             rold = rel(:,i)
             do k = 1, 3
                rel(k,i) = rel(k,i) + sqrt(tau)*grand()
             end do
             call fock_weight(wnew)
             ntry_ = ntry_ + 1
             if (urand() < min(1.0_dp, exp(wnew-wold))) then
                wold = wnew ; nacc_ = nacc_ + 1
             else
                rel(:,i) = rold
             end if
          end do
          if (is_ <= nequil) cycle
          if (mod(is_-nequil, ndecorr) /= 0) cycle

          ! --- measurement over the combined basis ---
          !  index 0      : G_0 with photon number 0 (product state)
          !  index 1..nwin: G_1^(a) with photon number 1
          call fock_amplitudes(1, ngmax, fnpts, fspts, fvinv, gn, dgn, d2gn)
          do m = 0, nbft-1
             gv(m)      = gn(kidx(m))
             dgv(:,m,:) = dgn(:,kidx(m),:)
             d2gv(m,:)  = d2gn(kidx(m),:)
          end do
          vpot = ewald_energy(rel)
          do i = 1, nelec ; vpot = vpot + vext_of(rel(:,i)) ; end do
          do n = 0, nbft-1
             tn = c0 ; pn = c0
             do i = 1, nelec
                call fock_logderiv(i, ai, bi)
                atmp = gv(n)*ai + dgv(:,n,i)
                tn = tn - 0.5_dp*( gv(n)*(bi + dot_product_c(ai,ai))        &
                          + 2.0_dp*dot_product_c(ai,dgv(:,n,i))             &
                          + d2gv(n,i) )
                pn = pn - iu*dot_product_c(cmplx(peps(:,1),0.0_dp,dp), atmp)
             end do
             do m = 0, nbft-1
                an = c0
                if (nphl(m) == nphl(n)) an = tn                             &
                     + (vpot + wt*(real(nphl(n),dp)+0.5_dp))*gv(n)
                qmn = 0.0_dp
                if (nphl(m) == nphl(n)+1) qmn = sqrt(real(nphl(n)+1,dp)     &
                     /(2.0_dp*wt))
                if (nphl(m) == nphl(n)-1) qmn = sqrt(real(nphl(n),dp)       &
                     /(2.0_dp*wt))
                an = an + lambda_c*qmn*pn
                if (mod(int(ns_),2) == 0) then
                   sacc(m,n) = sacc(m,n) + conjg(gv(m))*gv(n)
                   hacc(m,n) = hacc(m,n) + conjg(gv(m))*an
                else
                   sacc2(m,n) = sacc2(m,n) + conjg(gv(m))*gv(n)
                   hacc2(m,n) = hacc2(m,n) + conjg(gv(m))*an
                end if
             end do
          end do
          ns_ = ns_ + 1.0_dp
       end do
       hm = hacc/ns_ ; sm = sacc/ns_
       hb = hacc2/ns_ ; sb = sacc2/ns_
       hb = 0.5_dp*(hb + conjg(transpose(hb)))
       sb = 0.5_dp*(sb + conjg(transpose(sb)))
       hm = 0.5_dp*(hm + conjg(transpose(hm)))     ! symmetrize
       sm = 0.5_dp*(sm + conjg(transpose(sm)))
       hsave = hm
       call zheev('V','U', nb_, sm, nb_, sev, work, 4*nb_, rwork, info)
       nkeep = 0
       do n = 1, nb_
          if (sev(n) > s_tol*maxval(sev)) nkeep = nkeep + 1
       end do
       if (nkeep < 1) then
          write(*,'(a)') '#   S is singular; skipping' ; exit
       end if
       allocate(xmat(nb_,nkeep), hp(nkeep,nkeep), cp(nkeep))
       m = 0
       do n = 1, nb_
          if (sev(n) <= s_tol*maxval(sev)) cycle
          m = m + 1
          !  sm has bounds (0:nfock,0:nfock); LAPACK's j-th eigenvector is
          !  therefore column j-1, NOT column j. Indexing it as sm(:,n)
          !  read out of bounds at nfock=0 (giving NaN) and selected the
          !  wrong eigenvectors for nfock>0.
          xmat(:,m) = sm(:,n-1)/sqrt(sev(n))
       end do
       hp = matmul(conjg(transpose(xmat)), matmul(hm, xmat))
       hp = 0.5_dp*(hp + conjg(transpose(hp)))
       call zheev('V','U', nkeep, hp, nkeep, ev, work, 4*nb_, rwork, info)
       if (info /= 0) then
          write(*,'(a,i0)') '#   zheev failed, info = ', info
          deallocate(xmat,hp,cp) ; exit
       end if
       cp = hp(1:nkeep,1)
       fcf(0:nbft-1) = matmul(xmat, cp)
       if (it == 1) write(*,'(a,i0,a,i0)') '#   S-truncation: kept ', nkeep, &
            ' of ', nb_
       deallocate(xmat,hp,cp)
       !  Rayleigh quotient on the INDEPENDENT half -- no diagonalization bias
       qnum = c0 ; qden = c0
       do m = 0, nbft-1 ; do n = 0, nbft-1
          qnum = qnum + conjg(fcf(m))*hb(m,n)*fcf(n)
          qden = qden + conjg(fcf(m))*sb(m,n)*fcf(n)
       end do ; end do
       eiter(it) = real(qnum/qden,dp)/nelec
       rat1 = 0.0_dp
       if (nbft >= 2) rat1 = abs(fcf(1)/fcf(0))
       write(*,'(i8,2es16.7,a,f6.3)') it, eiter(it), rat1,                   &
            '  acc=', real(nacc_,dp)/max(real(ntry_,dp),1.0_dp)
    end do

    !  Report the split-sample Rayleigh quotient: c is solved on half A,
    !  the quotient evaluated on the INDEPENDENT half B, so there is no
    !  diagonalization bias. Error from the scatter over passes.
    emean = 0.0_dp ; evar = 0.0_dp
    do it = 1, nfock_iter
       emean = emean + eiter(it) ; evar = evar + eiter(it)**2
    end do
    emean = emean/nfock_iter
    evar  = sqrt(max(evar/nfock_iter - emean**2,0.0_dp)                     &
                 /max(real(nfock_iter-1,dp),1.0_dp))
    write(*,'(a)') '#'
    write(*,'(a,f14.8,a,es11.3)') '#   FOCK  E/N = ', emean, ' +/- ', evar
    write(*,'(a)') '#   amplitudes |c_n|:'
    do n = 0, nbft-1
       write(*,'(a,i3,es14.5)') '#    k=', n, abs(fcf(n))
    end do
  end subroutine fock_driver

  !  log of the sampling weight  |Phi_0|^2 sum_n |c_n g_n|^2
  subroutine fock_weight(w)
    real(dp), intent(out) :: w
    integer, parameter :: nfg = 2
    complex(dp) :: gl(0:nfg), dgl(3,0:nfg,nelec), d2gl(0:nfg,nelec)
    complex(dp) :: r
    real(dp) :: uu
    integer :: nn
    !  Guiding function is the PRODUCT state |Phi_0|^2, held FIXED.
    !  Re-sampling from the updated wavefunction each pass was unstable:
    !  c_1 collapsed by five orders of magnitude over four iterations even
    !  though the first solve was correct. A fixed guide decouples the
    !  sampling from the solve, and c_1 is small enough that Phi_0 has the
    !  right support.
    call fock_amplitudes(1, nfg, fnpts, fspts, fvinv, gl, dgl, d2gl)
    r = c1
    uu = jastrow_total()
    w = 2.0_dp*logdet0 - 2.0_dp*uu
  end subroutine fock_weight

end program heg_pf_vmc
