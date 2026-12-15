! ================================================================================================================================ !
module seecs__drivers

  use seecs__kinds,  only: dp
  use seecs__system, only: die, stdout, stderr

  implicit none (type, external)

  public
  private :: dp, die, stdout, stderr

  interface rvsolve
    module procedure :: rvsolve_noecs
    module procedure :: rvsolve_ecs
  end interface rvsolve

  interface solve_curve
    module procedure :: solve_curve_real
    module procedure :: solve_curve_cplx
  end interface solve_curve

! ================================================================================================================================ !
contains
! ================================================================================================================================ !

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine solve_curve_real(basis, rvals, vvals, redmass, jrot, energies, coeffs, bl, br, nstates, vorder)
    !! Solve the TISE on a real-valued potential energy curve on an existing
    !! basis of B-splines and return the supported states.
    !! Energies are returned in ascending order.
    !! B-spline coefficients are normalized such that transpose(c) S c = 1, such
    !! that each state starts out positive at small R.
    !! This routine is only intended when ECS is not used.
    !!
    !! Returns all NACTIVE states by default. If you only want the lowest few, pass NSTATES
    !! Edge conditions are set by the basis:
    !!   NDROP(L/R) = 1 ->                     ψ    = 0      at that edge
    !!   NDROP(L/R) = 0, b(L/R) not present -> ψ'   = 0      at that edge
    !!   NDROP(L/R) = 0, b(L/R) yes present -> ψ'/ψ =-b(L/R) at that edge

    use seecs__basis,    only: basis_type
    use seecs__splines,  only: spline_data_type
    use seecs__hamilton, only: build_hamiltonian, solve_schrodinger, Vinterp

    implicit none(type, external)

    type(basis_type),      intent(in)           :: basis       !! The basis from `make_basis`
    real(dp),              intent(in)           :: rvals(:)    !! R-value grid
    real(dp),              intent(in)           :: vvals(:)    !! V(R)-values
    real(dp),              intent(in)           :: redmass     !! Reduced mass (electron atomic units NOT AMU)
    integer,               intent(in)           :: jrot        !! Rotational quantum number
    real(dp), intent(out), allocatable          :: energies(:) !! NSTATES energies
    real(dp), intent(out), allocatable          :: coeffs(:,:) !! NACTIVE × NSTATES coefficients
    real(dp),              intent(in), optional :: bl          !! -ψ'(Rmin)/ψ(Rmin)', only with NDROPL=0
    real(dp),              intent(in), optional :: br          !! -ψ'(Rmax)/ψ(Rmax)', only with NDROPR=0
    integer,               intent(in), optional :: nstates     !! Number of lowest states to compute; default=NACTIVE
    integer,               intent(in), optional :: vorder      !! Order of the interpolant of V(R); default=basis%kx

    integer  :: n, kv
    real(dp), allocatable :: w0(:)
    real(dp), allocatable :: H(:,:), S(:,:)
    type(spline_data_type) :: vspline_data

    if(basis % do_ecs) call die("ECS basis incompatible with real-valued TISE solver !")
    call check_curve(basis, rvals, vvals, present(bl), present(br))
    n = resolve_nstates(basis, nstates)
    kv = resolve_vorder(basis, rvals, vorder)
    allocate(w0(3*kv))

    call Vinterp(rvals, vvals, kv, vspline_data)

    allocate(H(basis%nbasis, basis%nbasis), S(basis%nbasis, basis%nbasis))
    call build_hamiltonian(basis%kx, basis%tx, redmass, jrot, basis%nq, basis%xq, basis%wq, vspline_data, w0, H, S)

    if(present(bl)) H(1,1)                        = H(1,1)                        + bl / (2*redmass)
    if(present(br)) H(basis%nbasis, basis%nbasis) = H(basis%nbasis, basis%nbasis) + br / (2*redmass)

    ! -- compute as many states as energies can hold
    allocate(energies(n))
    allocate(coeffs(basis%nactive, n))

    call solve_schrodinger(H, S, basis%idx, energies, coeffs)

  end subroutine solve_curve_real

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine solve_curve_cplx(basis, rvals, vvals, redmass, jrot, energies, coeffs, bl, br, do_warn, nstates, vorder)
    !! Solve the TISE on a real-valued potential energy curve on an existing
    !! basis of B-splines and return the supported states.
    !! Energies are returned in ascending order by their real part.
    !! B-spline coefficients are normalized such that transpose(c) S c = 1, such that
    !! the wavefunctions are positive as small R
    !! This routine is only intended when ECS is not used.
    !! If the basis carries an ECS contour, then it is used. Otherwise, this is just
    !! the unscaled problem with complex arithmetic.
    !!
    !! By default all NACTIVE states are returned. NSTATES returns only the lowest (by real energy) ones.
    !!
    !! Edge conditions are set by the basis:
    !!   NDROP(R/L) = 1 ->                     ψ    = 0      at that edge
    !!   NDROP(R/L) = 0, b(L/R) not present -> ψ'   = 0      at that edge
    !!   NDROP(R/L) = 0, b(L/R) yes present -> ψ'/ψ =-b(L/R) at that edge
    !!
    !! Logderivatives on the countour should probably not be supplied when doing ECS.
    !! I won't stop you, but I will warn you because probably most people don't want this.
    !! If you really really want to do this, set do_warn to false and the code
    !! won't say a word.

    use seecs__basis,    only: basis_type
    use seecs__splines,  only: spline_data_type
    use seecs__hamilton, only: build_hamiltonian, solve_schrodinger, Vinterp

    implicit none(type, external)

    type(basis_type), intent(in)               :: basis       !! The basis from `make_basis`
    real(dp),         intent(in)               :: rvals(:)    !! R-value grid
    real(dp),         intent(in)               :: vvals(:)    !! V(R)-values
    real(dp),         intent(in)               :: redmass     !! Reduced mass (electron atomic units NOT AMU)
    integer,          intent(in)               :: jrot        !! Rotational quantum number
    complex(dp),      intent(out), allocatable :: energies(:) !! NACTIVE energies
    complex(dp),      intent(out), allocatable :: coeffs(:,:) !! NACTIVE × NACTIVE coefficients
    complex(dp),      intent(in), optional     :: bl          !! -ψ'(Rmin)/ψ(Rmin)', only with NDROPL=0
    complex(dp),      intent(in), optional     :: br          !! -ψ'(Rmax)/ψ(Rmax)', only with NDROPR=0
    logical,          intent(in), optional     :: do_warn     !! Warn if using ECS with logderivative BC ?
    integer,          intent(in), optional     :: nstates     !! Number of lowest states to compute; default=NACTIVE
    integer,          intent(in), optional     :: vorder      !! Order of the interpolant of V(R); default=basis%kx

    integer :: n, kv
    real(dp) :: R0, theta
    complex(dp), allocatable :: H(:,:), S(:,:)
    logical :: do_warn_
    type(spline_data_type) :: vspline_data

    do_warn_ = .true. ; if(present(do_warn)) do_warn_ = do_warn

    associate(do_warn => do_warn_)

      call check_curve(basis, rvals, vvals, present(bl), present(br))
      n = resolve_nstates(basis, nstates)
      kv = resolve_vorder(basis, rvals, vorder)
      if(basis % do_ecs .AND. do_warn .AND. present(br)) then
        write(stderr, '("WARN: You have requested ECS while specifying a logderivative value on the contour.&
          & This might not be what you meant to do. If it is, pass do_warn=.false. to this routine to suppress&
          & this message.")')
      endif

      ! -- without ECS, place R0 on the box edge to avoid rotating nodes
      R0    = basis%tx(size(basis%tx, 1))
      theta = 0.0_dp
      if(basis%do_ecs) then
        R0 = basis%R0
        theta = basis%theta
      endif
      call Vinterp(rvals, vvals, kv, vspline_data)

      allocate(H(basis%nbasis, basis%nbasis), S(basis%nbasis, basis%nbasis))
      call build_hamiltonian(basis%kx, basis%tx, redmass, jrot, basis%nq, basis%xq, basis%wq, R0, theta, vspline_data, H, S)

      if(present(bl)) H(1,1)                        = H(1,1)                        + bl / (2*redmass)
      if(present(br)) H(basis%nbasis, basis%nbasis) = H(basis%nbasis, basis%nbasis) + br / (2*redmass)

    ! -- compute as many states as energies can hold
      allocate(energies(n))
      allocate(coeffs(basis%nactive, n))

      call solve_schrodinger(H, S, basis%idx, energies, coeffs)

    end associate

  end subroutine solve_curve_cplx

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  function resolve_vorder(basis, rvals, vorder) result(kv)
    !! Order of the interpolant of the potential: VORDER if given, otherwise kx from the basis
    use seecs__basis, only: basis_type
    implicit none(type, external)
    type(basis_type), intent(in)           :: basis
    real(dp),         intent(in)           :: rvals(:)
    integer,          intent(in), optional :: vorder
    integer :: kv
    kv = basis%kx ; if(present(vorder)) kv = vorder
    if(kv .lt. 2 .OR. kv .gt. size(rvals, 1)) then
      write(stderr, '("VORDER: ", I0)') kv
      write(stderr, '("# of points in the potential: ", I0)') size(rvals, 1)
      call die("2 ≤ VORDER ≤ [# of points in the potential] must be true !")
    endif
  end function resolve_vorder

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  function resolve_nstates(basis, nstates) result(n)
    !! # of states to return. NSTATES if given, otherwise all of em
    use seecs__basis, only: basis_type
    implicit none(type, external)
    type(basis_type), intent(in)           :: basis
    integer,          intent(in), optional :: nstates
    integer :: n
    n = basis%nactive
    if(present(nstates) .eqv. .false.) return
    if(nstates .lt. 1 .OR. nstates .gt. basis%nactive) then
      write(stderr, '("NSTATES: ", I0)') nstates
      write(stderr, '("NACTIVE: ", I0)') basis%nactive
      call die("1 ≤ NSTATES ≤ NACTIVE must be true !")
    endif
    n = nstates
  end function resolve_nstates

  ! ---------------------------------------------------------------------------------------------- !
  subroutine check_curve(basis, rvals, vvals, hasbl, hasbr)
    !! Make sure the inputs are okidoki

    use seecs__basis,  only: basis_type
    use seecs__arrays, only: size_check

    implicit none(type, external)

    type(basis_type), intent(in) :: basis
    real(dp),         intent(in) :: rvals(:), vvals(:)
    logical,          intent(in) :: hasbl, hasbr

    integer :: nrvals

    if(.not. allocated(basis%tx)) call die("The basis has not even been built yet !&
      & Did you forget to call `make_basis` ?")

    nrvals = size(rvals, 1)
    call size_check(vvals, nrvals, "VVALS")

    if(basis%tx(1) .lt. rvals(1) .OR. basis%tx(size(basis%tx, 1)) .gt. rvals(nrvals)) then
      write(stderr, '("B-spline boundary: ", 2ES25.15)') basis%tx(1), basis%tx(size(basis%tx, 1))
      write(stderr, '("R-grid   boundary: ", 2ES25.15)') rvals(1), rvals(nrvals)
      call die("The potential R-grid does not cover the B-spline box basis")
    endif

    if(hasbl .AND. basis%ndropl .ne. 0) call die("BL needs the edge B-spline ! Use NDROPL = 0")
    if(hasbr .AND. basis%ndropr .ne. 0) call die("BR needs the edge B-spline ! Use NDROPR = 0")

  end subroutine check_curve

  ! ---------------------------------------------------------------------------------------------- !
  subroutine rvsolve_noecs( rvals, vvals, jrot, kx, nelem, redmass, ndropl, ndropr, nwf, wf &
                                 , energies, brv, nR_wf, R_wf, rmin, rmax, dwf)
    !! Real-valued driver (no ECS) to return NWF (ro)vibrational wavefunctions (and their energies)
    !! solved on the grid RVALS, on which the potential VVALS was evaluated for a given rotational
    !! level JROT. No ECS means that this only calculates bound/box states only.
    !!
    !! Wavefunctions are evaluated on a uniform grid R_WF of NR_WF points on [RMIN, RMAX].
    !! When RMIN/RMAX are not supplied, they are taken as the endpoints of the input grid.
    !!

    use seecs__arrays, only: size_check
    use seecs__basis,  only: basis_type, make_basis, evaluate_wf, get_nodes_and_weights, build_overlap_matrix

    implicit none (type, external)

    real(dp), intent(in)  :: rvals(:)       !! Grid of R-values
    real(dp), intent(in)  :: vvals(:)       !! Grid of V(R)-values
    integer,  intent(in)  :: jrot           !! Rotational quantum number j/N
    integer,  intent(in)  :: kx             !! B-spline order (kx = p + 1)
    integer,  intent(in)  :: nelem          !! Number of knot intervals (should be >> NWF)
    real(dp), intent(in)  :: redmass        !! Reduced mass μ in atomic (electron-mass) units
    integer,  intent(in)  :: ndropl         !! Number of B-spline functions dropped on the left (small R) edge
    integer,  intent(in)  :: ndropr         !! Number of B-spline functions dropped on the right (large R) edge
    integer,  intent(in)  :: nwf            !! Number of wavefunctions/energies to return (lowest first)
    real(dp), intent(out) :: wf(:,:)        !! The NR_WF x NWF wavefunctions ψ(R), evaluated on R_WF
    real(dp), intent(out) :: energies(:)    !! The NWF energies
    real(dp), intent(out) :: brv(:)         !! Rotational constant B per state
    integer,  intent(in)  :: nR_wf          !! Number of wavefunction evaluation points
    real(dp), intent(out) :: R_wf(:)        !! The NR_WF uniform evaluation grid
    real(dp), intent(in),  optional :: rmin     !! Lower bound of eval grid [default RVALS(1)]
    real(dp), intent(in),  optional :: rmax     !! Upper bound of eval grid [default RVALS(N)]
    real(dp), intent(out), optional :: dwf(:,:) !! The NR_WF × NWF derivatives ψ'(R), evaluated on R_WF

    integer  :: nrvals, iv
    real(dp),    allocatable :: energies_nwf(:), wfcoeffs(:,:)
    real(dp),    allocatable :: Rq(:), wq(:), W(:,:)
    type(basis_type) :: basis

    nrvals = size(rvals, 1)
    call size_check(vvals,    nrvals,        "VVALS")
    call size_check(energies, nwf,           "ENERGIES")
    call size_check(brv,      nwf,           "BRV")
    call size_check(wf,       [nR_wf, nwf],  "WF")

    call make_basis(basis, rvals(1), rvals(nrvals), kx, nelem, ndropl, ndropr)
    call build_eval_grid(rvals, nR_wf, R_wf, rmin, rmax)

    if(nwf .lt. 1) then
      write(stderr, '("NWF: ", I0)') nwf
     call die("NWF must be at least 1")
    endif
    if(nwf .gt. basis%nactive) then
      write(stderr, '("NWF:     ", I0)') nwf
      write(stderr, '("NACTIVE: ", I0)') basis % nactive
      call die("B-spline basis is smaller than the requested number of wavefunctions ! ")
    endif

    ! -- solve Hc = ESc in the reduced subspace for the lowest NWF states
    call solve_curve(basis, rvals, vvals, redmass, jrot, energies_nwf, wfcoeffs, nstates=nwf)

    ! -- evaluate on R_WF
    energies(1:nwf) = energies_nwf
    call evaluate_wf(basis, wfcoeffs, R_wf, wf, dwf)

    ! -- rotational constant Bv= cv⁺ W cv, W = 1/(2μR²)
    call get_nodes_and_weights(basis, Rq, wq)
    call build_overlap_matrix(basis, 1.0_dp/(2.0_dp*redmass*Rq**2), W)

    do iv=1, nwf
      brv(iv) = sum(wfcoeffs(:, iv) * matmul(W, wfcoeffs(:, iv)))
    enddo

  end subroutine rvsolve_noecs

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine rvsolve_ecs( rvals, vvals, jrot, kx, nelem, redmass, ndropl, ndropr, nwf, R0, theta &
                               , wf, energies, brv, nR_wf, R_wf, rmin, rmax, dwf)
    !! Complex-valued driver (allows ECS) to return NWF (ro)vibrational wavefunctions (and their energies)
    !! solved on the grid RVALS, on which the potential VVALS was evaluated for a given rotational
    !! level JROT. ECS means that this can calculate bound states in the continuum that are not just
    !! box states.
    !!
    !! Wavefunctions are evaluated on a uniform grid R_WF of NR_WF points on [RMIN, RMAX].
    !! When RMIN/RMAX are not supplied, they are taken as the endpoints of the input grid.

    use seecs__arrays, only: size_check
    use seecs__basis,  only: basis_type, make_basis, evaluate_wf, get_nodes_and_weights, build_overlap_matrix

    implicit none (type, external)

    real(dp),    intent(in)  :: rvals(:)       !! Grid of R-values
    real(dp),    intent(in)  :: vvals(:)       !! Grid of V(R)-values
    integer,     intent(in)  :: jrot           !! Rotational quantum number j/N
    integer,     intent(in)  :: kx             !! B-spline order (kx = p + 1)
    integer,     intent(in)  :: nelem          !! Number of knot intervals (should be >> NWF)
    real(dp),    intent(in)  :: redmass        !! Reduced mass μ in atomic (electron-mass) units
    integer,     intent(in)  :: ndropl         !! Number of B-spline functions dropped on the left (small R) edge
    integer,     intent(in)  :: ndropr         !! Number of B-spline functions dropped on the right (large R) edge
    integer,     intent(in)  :: nwf            !! Number of wavefunctions/energies to return (lowest first)
    real(dp),    intent(in)  :: R0             !! ECS scaling radius (snapped to nearest interior knot)
    real(dp),    intent(in)  :: theta          !! ECS scaling angle, in radians
    complex(dp), intent(out) :: wf(:,:)        !! The NR_WF x NWF wavefunctions ψ(R), evaluated on R_WF
    complex(dp), intent(out) :: energies(:)    !! The NWF energies
    complex(dp), intent(out) :: brv(:)         !! Rotational constant B per state.
    integer,     intent(in)  :: nR_wf          !! Number of wavefunction evaluation points
    real(dp),    intent(out) :: R_wf(:)        !! The NR_WF uniform evaluation grid
    real(dp),    intent(in), optional :: rmin      !! Lower bound of eval grid [default RVALS(1)]
    real(dp),    intent(in), optional :: rmax      !! Upper bound of eval grid [default RVALS(N)]
    complex(dp), intent(out), optional :: dwf(:,:) !! The NR_WF × NWF derivatives ψ'(R)

    integer  :: nrvals, iv
    real(dp),    allocatable :: Rq(:), wq(:)
    complex(dp), allocatable :: energies_nwf(:), wfcoeffs(:,:)
    complex(dp), allocatable :: zq(:), W(:,:)
    type(basis_type) :: basis

    nrvals = size(rvals, 1)
    call size_check(vvals,    nrvals,        "VVALS")
    call size_check(energies, nwf,           "ENERGIES")
    call size_check(brv,      nwf,           "BRV")
    call size_check(wf,       [nR_wf, nwf],  "WF")

    call make_basis(basis, rvals(1), rvals(nrvals), kx, nelem, ndropl, ndropr, R0, theta)
    call build_eval_grid(rvals, nR_wf, R_wf, rmin, rmax)

    if(nwf .lt. 1) then
      write(stderr, '("NWF: ", I0)') nwf
     call die("NWF must be at least 1 !")
    endif
    if(nwf .gt. basis%nactive) then
      write(stderr, '("NWF:     ", I0)') nwf
      write(stderr, '("NACTIVE: ", I0)') basis % nactive
     call die("B-spline basis is smaller than the requested number of wavefunctions ! ")
    endif

    ! -- don't snap sneakily
    write(stdout, '(A, ES25.15, A, ES25.15, A)') &
      "ECS scaling radius: requested R0 = ", R0, " bohr, got snapped to the knot at R0 = ", basis % R0, " bohr"

    ! -- solve the complex generalized problem Hc = ESc in the reduced subspace, keep the lowest NWF states
    call solve_curve(basis, rvals, vvals, redmass, jrot, energies_nwf, wfcoeffs, nstates=nwf)

    ! -- evaluate them on R_WF
    energies(1:nwf) = energies_nwf
    call evaluate_wf(basis, wfcoeffs, R_wf, wf, dwf)

    ! -- rotational constant Bv= cv⁺ W cv, W = 1/(2μz²) on the contour
    call get_nodes_and_weights(basis, Rq, wq, zq)
    call build_overlap_matrix(basis, 1.0_dp/(2.0_dp*redmass*zq**2), W)

    do iv=1, nwf
      ! -- NOT the inner product
      brv(iv) = sum(wfcoeffs(:, iv) * matmul(W, wfcoeffs(:, iv)))
    enddo

  end subroutine rvsolve_ecs

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine build_eval_grid(rvals, nR_wf, R_wf, rmin, rmax)
    !! Build the NR_WF-point wavefunction evaluation grid on [RMIN, RMAX]. RMIN/RMAX are optional and
    !! default to the endpoints of the input grid RVALS.

    use seecs__arrays, only: size_check
    use seecs__system, only: die

    implicit none (type, external)

    real(dp), intent(in)  :: rvals(:)
    integer,  intent(in)  :: nR_wf
    real(dp), intent(out) :: R_wf(:)
    real(dp), intent(in), optional :: rmin, rmax

    integer  :: i, nrvals
    real(dp) :: rmin_, rmax_, dR

    nrvals = size(rvals, 1)

    if(nR_wf .lt. 1) call die("NR_WF must be >= 1")
    call size_check(R_wf, nR_wf, "R_WF")

    ! -- resolve the range, defaulting to the input-grid endpoints
    rmin_ = rvals(1)      ; if(present(rmin)) rmin_ = rmin
    rmax_ = rvals(nrvals) ; if(present(rmax)) rmax_ = rmax

    associate(rmin => rmin_, rmax=> rmax_)

      if(rmin .lt. rvals(1))      call die("RMIN lies below the potential grid RVALS(1)")
      if(rmax .gt. rvals(nrvals)) call die("RMAX lies above the potential grid RVALS(NRVALS)")
      if(rmin .gt. rmax) call die("RMIN > RMAX detected, not allowed")

      if(nR_wf .eq. 1) then
        R_wf(1) = rmin
      else
        dR = (rmax - rmin) / real(nR_wf - 1, kind=dp)
        R_wf = [( rmin + real(i - 1, kind=dp)*dR, i = 1, nR_wf )]
      endif

    end associate

  end subroutine build_eval_grid

! ================================================================================================================================ !
end module seecs__drivers
! ================================================================================================================================ !
