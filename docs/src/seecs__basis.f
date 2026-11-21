! ================================================================================================================================ !
module seecs__basis

  use seecs__kinds,  only: dp
  use seecs__system, only: die, stderr

  implicit none(type, external)

  public
  private :: dp, die, stderr

  type basis_type
    integer  :: kx      = 0         !! B-spline order p+1
    integer  :: nelem   = 0         !! # knot intervals
    integer  :: nbasis  = 0         !! # B-splines before BC enforcement
    integer  :: nactive = 0         !! # B-splines after  BC enforcement (NBASIS - NDROPL - NDROPR)
    integer  :: ndropl  = 0         !! # B-splines dropped at the small-R (left edge)
    integer  :: ndropr  = 0         !! # B-splines dropped at the large-R (right edge)
    integer  :: nq      = 0         !! # of Gauss-Legendre (GL) nodes per element
    logical  :: do_ecs  = .false.   !! Controls whether we do ECS
    real(dp) :: R0      = 0._dp     !! ECS scaling radius (bohr)
    real(dp) :: theta   = 0._dp     !! ECS scaling angle (radians)
    real(dp), allocatable :: tx(:)  !! Knot vector (clamped)
    real(dp), allocatable :: xq(:)  !! GL nodes   on [-1, 1]
    real(dp), allocatable :: wq(:)  !! GL weights on [-1, 1]
    integer,  allocatable :: idx(:) !! Active B-spline indices
  end type basis_type

  interface build_overlap_matrix
    module procedure :: build_overlap_matrix_real
    module procedure :: build_overlap_matrix_cplx
  end interface build_overlap_matrix

  interface evaluate_wf
    module procedure :: evaluate_wf_real
    module procedure :: evaluate_wf_cplx
  end interface evaluate_wf

  interface get_edge_vals
    module procedure :: get_edge_vals_real
    module procedure :: get_edge_vals_cplx
  end interface get_edge_vals

! ================================================================================================================================ !
contains
! ================================================================================================================================ !

  ! -------------------------------------------------------------------------- !
  subroutine make_basis(basis, rmin, rmax, kx, nelem, ndropl, ndropr, R0, theta)
    !! Build a B-spline basis of order KX with NELEM knot intervals in the interval [RMIN, RMAX].
    !! If R0 and theta are both present, the basis carries the ECS contour
    !!
    !!   z(R) = R0 + (R - R0) * exp(iθ),
    !!
    !! for R > R0, where R0 is snapped to the nearest interior knot.

    use seecs__splines, only: build_knots, gauss_legendre

    implicit none (type, external)

    type(basis_type), intent(out) :: basis
    real(dp),         intent(in)  :: rmin           !! left (small R)  edge of the R-grid
    real(dp),         intent(in)  :: rmax           !! right (large R) edge of the R-grid
    integer,          intent(in)  :: kx             !! B-spline order
    integer,          intent(in)  :: nelem          !! # of knot intervals
    integer,          intent(in)  :: ndropl         !! # of B-splines to drop at RMIN
    integer,          intent(in)  :: ndropr         !! # of B-splines to drop at RMAX
    real(dp),         intent(in), optional :: R0    !! ECS scaling radius (bohr; omit xor pass with THETA)
    real(dp),         intent(in), optional :: theta !! ECS scaling angle (radians; omit xor pass with R0)

    integer :: i, px

    ! -- check variables
    if(kx .lt. 2) then
      write(stderr, '("KX: ", I0)') kx
      call die("B-spline order KX must be at least 2")
    endif
    if(ndropl .lt. 0 .OR. ndropr .lt. 0) then
      write(stderr, '("NDROPL: ", I0)') ndropl
      write(stderr, '("NDROPR: ", I0)') ndropr
      call die("Both NDROPL and NDROPR must be non-negative")
    endif
    if(present(R0) .neqv. present(theta)) then
      write(stderr, '("R0 present ?    ", L0)') present(R0)
      write(stderr, '("THETA present ? ", L0)') present(theta)
      call die("R0 and THETA must be both omitted or present. Can't use one without the other")
    endif
    if(rmin .ge. rmax) then
      write(stderr, '("RMIN: ", F10.4)') RMIN
      write(stderr, '("RMAX: ", F10.4)') RMAX
      call die("RMIN must be less than RMAX")
    endif

    basis % kx     = kx
    basis % nelem  = nelem
    basis % ndropl = ndropl
    basis % ndropr = ndropr

    call build_knots(rmin, rmax, kx, nelem, basis % tx, basis % nbasis)

    basis % idx     = [(i, i = 1 + ndropl, basis % nbasis - ndropr)]
    basis % nactive = size(basis%idx, 1)
    if(basis % nactive .lt. 1) call die("No B-splines remain after applying boundary conditions&
      & with NDROPL and NDROPR !")

    px = kx - 1
    basis % nq = ceiling(real(3*px + 1, kind=dp) / 2.0_dp) + 1
    allocate(basis % xq(basis % nq))
    allocate(basis % wq(basis % nq))
    call gauss_legendre(basis % nq, basis % xq, basis % wq)

    ! vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv !
    ! vvvvvvvvvvvvv ECS only vvvvvvvvvvvvv !
    basis % do_ecs = present(R0)
    if(.not. basis % do_ecs) return

    ! -- check ECS variables now that they matter
    if(R0 .le. rmin .OR. R0 .ge. rmax) then
      write(stderr, '("RMIN: ", F10.4)') RMIN
      write(stderr, '("RMAX: ", F10.4)') RMAX
      write(stderr, '("R0:   ", F10.4)') R0
      call die("RMIN < R0 < RMAX must be true !")
    endif

    basis % R0    = snap2knot(basis % tx, kx, basis % nbasis, R0)
    basis % theta = theta
    ! ^^^^^^^^^^^^^ ECS only ^^^^^^^^^^^^^ !
    ! ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^ !

  end subroutine make_basis

  ! -------------------------------------------------------------------------- !
  function snap2knot(tx, kx, nbasis, R0) result(snapped)
    !! Snap ECS scaling radius R0 to the nearest interior knot

    implicit none(type, external)

    real(dp), intent(in) :: tx(:)
    integer,  intent(in) :: kx, nbasis
    real(dp), intent(in) :: R0
    real(dp) :: snapped

    integer :: i, kxp1

    kxp1 = kx + 1
    if(nbasis .lt. kxp1) then
      write(stderr, '("NBASIS: ", I0)') nbasis
      write(stderr, '("KX + 1: ", I0)') kxp1
      call die("NBASIS < KX + 1 => no interior knots ! Refusing to snap R0 to nothing.&
        & Maybe increase NELEM ?")
    endif

    i = kx + minloc(abs(tx(kxp1:nbasis) - R0), 1)
    snapped = tx(i)

  end function snap2knot

  ! -------------------------------------------------------------------------- !
  subroutine get_nodes_and_weights(basis, Rq, wq, zq)
    !! Get the quadrature nodes Rq, weights wq, and optionally the contour zq

    use seecs__constants, only: im

    implicit none(type, external)

    type(basis_type),         intent(in)            :: basis
      !! The basis ...
    real(dp),    allocatable, intent(out)           :: Rq(:)
      !! R-nodes (nelem * nq)
    real(dp),    allocatable, intent(out)           :: wq(:)
      !! weights (nelem * nq)
    complex(dp), allocatable, intent(out), optional :: zq(:)
      !! contour points (nelem * nq)

    integer :: p, n
    integer :: ie, iq
    real(dp) :: tl, tr, jacob

    p     = basis % kx - 1
    allocate(Rq(basis%nelem * basis%nq), wq(basis%nelem * basis%nq))

    n = 0
    do ie = 1, basis%nelem
      tl = basis % tx(p + ie)
      tr = basis % tx(p + ie + 1)
      jacob = (tr - tl)/2.0_dp
      do iq = 1, basis%nq
        n = n + 1
        Rq(n) = (tr + tl)/2.0_dp + jacob * basis % xq(iq)
        wq(n) = basis % wq(iq) * jacob
      enddo
    enddo

    ! vvvvvvvvvvvvvv ECS vvvvvvvvvvvvvv !
    if(.not. present(zq)) return
    zq = cmplx(Rq, kind=dp)
    if(.not. basis % do_ecs) return
    where(Rq .gt. basis % R0) zq = basis % R0 + (Rq - basis % R0) * exp(im * basis%theta)

  end subroutine get_nodes_and_weights

  ! -------------------------------------------------------------------------- !
  subroutine build_overlap_matrix_real(basis, f, M)
    !! Builds the weighted B-spline overlap matrix
    !!
    !!   M_{ij} = ∫ dR B_i(R) f(R) B_j(R)
    !!
    !! over the active B-splines for f(R) ∈ ℛ

    implicit none(type, external)

    type(basis_type),      intent(in)  :: basis
    real(dp),              intent(in)  :: f(:)
    real(dp), allocatable, intent(out) :: M(:,:)

    complex(dp), allocatable :: Mc(:,:)

    if(basis % do_ecs) call die("ECS requires a complex f(R), but you gave me a real-valued function !")

    call build_overlap_matrix_cplx(basis, cmplx(f, kind=dp), Mc)
    M = real(Mc, kind=dp)

  end subroutine build_overlap_matrix_real

  ! -------------------------------------------------------------------------- !
  subroutine build_overlap_matrix_cplx(basis, f, M)
    !! Builds the weighted B-spline overlap matrix
    !!
    !!   M_{ij} = ∫ dz B_i(R) f(z(R)) B_j(R)
    !!
    !! over the active B-splines for f(R) ∈ ℭ

    use seecs__arrays,    only: size_check
    use seecs__splines,   only: dintrv, dbspvd
    use seecs__constants, only: im

    implicit none(type, external)

    type(basis_type),         intent(in)  :: basis
    complex(dp),              intent(in)  :: f(:)
    complex(dp), allocatable, intent(out) :: M(:,:)

    integer :: kx, p, nt, lwork, ilo, ie, iq, mflag, iflag, g0, gi, gk
    integer :: n, ileft, i, k
    real(dp) :: tl, tr, jacob, x0
    real(dp), allocatable :: work(:)
    real(dp), allocatable :: vnikx(:,:)
    complex(dp), allocatable :: Mfull(:,:)
    complex(dp) :: fax

    kx    = basis % kx
    p     = kx - 1
    nt    = size(basis % tx, 1)
    lwork = kx + 1
    ilo   = 1

    call size_check(f, basis%nelem * basis%nq, "F(R)")

    allocate(Mfull(basis%nbasis, basis%nbasis), source=(0.0_dp, 0.0_dp))
    allocate(vnikx(kx, 1))
    allocate(work((lwork*(lwork+1))/2))

    n = 0

    elements: do ie = 1, basis%nelem

      tl = basis%tx(p+ie)
      tr = basis%tx(p+ie+1)
      jacob = (tr - tl)/2.0_dp

      nodes: do iq=1, basis%nq

        n = n + 1
        x0 = (tr+tl)/2.0_dp + jacob*basis%xq(iq)

        fax = basis%wq(iq) * jacob*f(n)
        if(basis % do_ecs .AND. x0 .gt. basis%R0) fax = fax * exp(im * basis%theta)

        call dintrv(basis%tx, nt, x0, ilo, ileft, mflag, extrap = .false.)
        if(ileft .lt. kx) call die("ileft < kx after DINTRV")

        call dbspvd(basis%tx, kx, 1, x0, ileft, kx, vnikx, work, iflag)
        if(iflag .ne. 0) call die("DBSPVD failed while building the overlap matrix M")

        g0 = ileft - kx
        do k=1, kx
          gk = g0 + k
          do i = 1, kx
            gi = g0 + i
            Mfull(gi, gk) = Mfull(gi, gk) + fax * vnikx(i,1) * vnikx(k,1)
          enddo
        enddo

      enddo nodes
    enddo elements

    M = Mfull(basis%idx, basis%idx)

  end subroutine build_overlap_matrix_cplx

  ! -------------------------------------------------------------------------- !
  subroutine evaluate_splines_at(basis, R, nderiv, ilo, ileft, vnikx, work)
    !! Evaluates the nonzero splines at R with NDERIV derivatives

    use seecs__splines, only: dintrv, dbspvd

    implicit none(type, external)

    type(basis_type), intent(in)    :: basis
    real(dp),         intent(in)    :: R
    integer,          intent(in)    :: nderiv
    integer,          intent(inout) :: ilo
    integer,          intent(out)   :: ileft
    real(dp),         intent(out)   :: vnikx(:,:)
    real(dp),         intent(out)   :: work(:)

    integer :: nt, mflag, iflag
    real(dp) :: tl, tr, dt, x

    nt = size(basis%tx, 1)
    tl = basis%tx(basis%kx)
    tr = basis%tx(basis%nbasis + 1)
    ! -- for shifting R so that it's inside the interval by a teeny bit
    dt = 10 * epsilon(1._dp) * max(1.0_dp, abs(tl), abs(tr))

    if(R .lt. tl - dt .OR. R .gt. tr + dt) then
      write(stderr, '("tshift:          ", ES12.4)') dt
      write(stderr, '("R:               ", ES12.4)') R
      write(stderr, '("tleft  - tshift: ", ES12.4)') tl
      write(stderr, '("tright + tshift: ", ES12.4)') tr
      call die("Trying to evaluate R outside of the box !")
    endif
    x = min(max(R, tl + dt), tr - dt)

    call dintrv(basis%tx, nt, x, ilo, ileft, mflag, extrap = .false.)
    if(ileft .lt. basis%kx) then
      write(stderr, '("ILEFT: ", I0)') ileft
      write(stderr, '("KX:    ", I0)') basis%kx
      call die("ILEFT < kx in wavefunction evaluation")
    elseif(ileft .gt. nt - basis%kx) then
      write(stderr, '("ILEFT:   ", I0)') ileft
      write(stderr, '("NT - KX: ", I0)') nt - basis%kx
      call die("ILEFT > nt - kx in wavefunction evaluation")
    endif

    call dbspvd(basis%tx, basis%kx, nderiv, x, ileft, basis%kx, vnikx, work, iflag)
    if(iflag .ne. 0) then
      write(stderr, '("IFLAG: ", I0)') iflag
      call die("DBSPVD failed in wavefunction evaluation")
    endif

  end subroutine evaluate_splines_at

  ! -------------------------------------------------------------------------- !
  subroutine evaluate_wf_real(basis, coeffs, R, wf, dwf)
    !! Evaluate the real-valued wavefunctions on a real-valued
    !! R-grid (and optionally their derivatives)

    use seecs__arrays, only: size_check

    implicit none(type, external)

    type(basis_type), intent(in)            :: basis
    real(dp),         intent(in)            :: coeffs(:,:)
      !! NACTIVE × NM coefficients of NM states
    real(dp),         intent(in)            :: R(:)
      !! NR evaluation points
    real(dp),         intent(out)           :: wf(:,:)
      !! ψ on the grid for each wf, NR × NM
    real(dp),         intent(out), optional :: dwf(:,:)
      !! ψ' on the grid for each wf, NR × NM

    integer :: i, nR, nm, iR, ilo, ileft, irow, nderiv, lwork
    real(dp), allocatable :: vnikx(:,:), work(:)

    nR = size(R, 1)
    nm = size(coeffs, 2)

    call size_check(coeffs, [basis%nactive, nm], "COEFFS")
    call size_check(wf,     [nR,            nm], "WF")
    nderiv = 1
    if(present(dwf)) then
      call size_check(dwf, [nR, nm], "DWF")
      nderiv = 2
      dwf = 0.0_dp
    endif

    lwork = basis%kx + 1
    allocate(vnikx(basis % kx, nderiv))
    allocate(work((lwork*(lwork+1))/2))
    ilo = 1
    wf = 0.0_dp

    do iR = 1, nR
      call evaluate_splines_at(basis, R(iR), nderiv, ilo, ileft, vnikx, work)
      do i=1, basis%kx
        irow = get_active_row_idx(basis, ileft - basis%kx + i)
        ! -- inactive
        if(irow .eq. 0) cycle
        wf(iR, :) = wf(iR, :) + vnikx(i, 1) * coeffs(irow, :)
        if(.not. present(dwf)) cycle
        dwf(iR, :) = dwf(iR, :) + vnikx(i, 2) * coeffs(irow, :)
      enddo
    enddo

  end subroutine evaluate_wf_real

  ! -------------------------------------------------------------------------- !
  subroutine evaluate_wf_cplx(basis, coeffs, R, wf, dwf)
    !! Evaluate complex wavefunctions and optionally their first deritvatives
    !! on an R-grid. In the case of ECS at R > R0, the wavefunction is evaluated
    !! on the contour [ ψ(z(R)) ] and its derivative is given by e^{-iθ} dψ/dR

    use seecs__arrays,    only: size_check
    use seecs__constants, only: im

    implicit none(type, external)

    type(basis_type), intent(in)            :: basis
    complex(dp),      intent(in)            :: coeffs(:,:)
      !! NACTIVE × NM coefficients of NM states
    real(dp),         intent(in)            :: R(:)
      !! NR evaluation points
    complex(dp),      intent(out)           :: wf(:,:)
      !! ψ on the grid for each wf, NR × NM
    complex(dp),      intent(out), optional :: dwf(:,:)
      !! ψ' on the grid for each wf, NR × NM

    integer :: nR, nm, iR, i, ilo, ileft, irow, nderiv, lwork
    real(dp), allocatable :: vnikx(:,:), work(:)

    nR = size(R, 1)
    nm = size(coeffs, 2)
    call size_check(coeffs, [basis%nactive, nm], "COEFFS")
    call size_check(wf, [nR, nm], "WF")
    nderiv = 1
    if(present(dwf)) then
      call size_check(dwf, [nR, nm], "DWF")
      nderiv = 2
      dwf    = (0.0_dp, 0.0_dp)
    endif

    lwork = basis%kx + 1
    allocate(vnikx(basis%kx, nderiv))
    allocate(work((lwork*(lwork+1))/2))
    ilo = 1
    wf = (0.0_dp, 0.0_dp)

    do iR = 1, nR
      call evaluate_splines_at(basis, R(iR), nderiv, ilo, ileft, vnikx, work)
      do i = 1, basis%kx
        irow = get_active_row_idx(basis, ileft - basis%kx + i)
        ! -- inactive
        if(irow .eq. 0) cycle
        wf(iR, :) = wf(iR, :) + vnikx(i, 1) * coeffs(irow, :)
        if(.not. present(dwf)) cycle
        dwf(iR, :) = dwf(iR, :) + vnikx(i, 2) * coeffs(irow, :)
      enddo
      if(.not. present(dwf))  cycle
      if(.not. basis%do_ecs)  cycle
      if(R(iR) .le. basis%R0) cycle
      dwf(iR, :) = dwf(iR, :) * exp(-im * basis % theta)
    enddo

  end subroutine evaluate_wf_cplx

  ! -------------------------------------------------------------------------- !
  subroutine get_edge_vals_real(basis, coeffs, wfl, dwfl, wfr, dwfr)
    !! Get the value and derivative of each state at the left and right boundaries:
    !!
    !!   ψ(Rmin) = c_1
    !!   ψ(Rmax) = c_N
    !!   ψ'(Rmin) = (kx-1) * (c_2 - c_1)     / (first_interior_knot - Rmin)
    !!   ψ'(Rmax) = (kx-1) * (c_N - c_{N-1}) / (Rmax - last_interior_knot)

    use seecs__arrays, only: size_check

    implicit none(type, external)

    type(basis_type), intent(in)  :: basis
    real(dp),         intent(in)  :: coeffs(:,:) !! NACTIVE × NM coefficients of the NM wavefunctions
    real(dp),         intent(out) :: wfl(:)      !! ψ(Rmin)  for NM states
    real(dp),         intent(out) :: dwfl(:)     !! ψ(Rmin)' for NM states
    real(dp),         intent(out) :: wfr(:)      !! ψ(Rmax)  for NM states
    real(dp),         intent(out) :: dwfr(:)     !! ψ(Rmax)' for NM states

    integer  :: nm, n, kx
    real(dp) :: hl, hr
    real(dp), allocatable :: c2(:), cnm1(:)

    nm = size(coeffs, 2)

    call size_check(coeffs, [basis%nactive, nm], "COEFFS")
    call size_check(wfl,  nm, "WFL")
    call size_check(dwfl, nm, "DWFL")
    call size_check(wfr,  nm, "WFR")
    call size_check(dwfr, nm, "DWFR")
    if(basis % nbasis .lt. 2) then
      write(stderr, '("NBASIS: ", I0)') basis%nbasis
      call die("Need at least two B-splines for edge values !")
    endif

    n  = basis % nbasis
    kx = basis % kx
    hl = basis % tx(kx + 1) - basis % tx(2)
    hr = basis % tx(n+kx-1) - basis % tx(n)

    wfl = get_active_row(1)
    wfr = get_active_row(n)

    associate(c1 => wfl, cn => wfr)
      c2   = get_active_row(2)   ! second B-spline coefficient
      cnm1 = get_active_row(n-1) ! N-1    B-spline coefficient
      dwfl = (kx-1) * (c2 - c1)   / hl
      dwfr = (kx-1) * (cn - cnm1) / hr
    end associate

  contains

    pure function get_active_row(ig) result(row)
      integer, intent(in) :: ig
      real(dp) :: row(nm)
      integer :: irow
      row = 0
      irow = get_active_row_idx(basis, ig)
      if(irow .eq. 0) return
      row = coeffs(irow, :)
    end function get_active_row

  end subroutine get_edge_vals_real

  ! -------------------------------------------------------------------------- !
  subroutine get_edge_vals_cplx(basis, coeffs, wfl, dwfl, wfr, dwfr)
    !! Get the value and derivative of each state at the left and right boundaries:
    !!
    !!   ψ(Rmin) = c_1
    !!   ψ(Rmax) = c_N
    !!   ψ'(Rmin) = (kx-1) * (c_2 - c_1)     / (first_interior_knot - Rmin)
    !!   ψ'(Rmax) = (kx-1) * (c_N - c_{N-1}) / (Rmax - last_interior_knot)

    use seecs__arrays,    only: size_check
    use seecs__constants, only: im

    implicit none(type, external)

    type(basis_type), intent(in)  :: basis
    complex(dp),      intent(in)  :: coeffs(:,:) !! NACTIVE × NM coefficients of the NM wavefunctions
    complex(dp),      intent(out) :: wfl(:)      !! ψ(Rmin)  for NM states
    complex(dp),      intent(out) :: dwfl(:)     !! ψ(Rmin)' for NM states
    complex(dp),      intent(out) :: wfr(:)      !! ψ(Rmax)  for NM states
    complex(dp),      intent(out) :: dwfr(:)     !! ψ(Rmax)' for NM states

    integer     :: nm, n, kx
    real(dp)    :: hl, hr
    complex(dp), allocatable :: c2(:), cnm1(:)

    nm = size(coeffs, 2)

    call size_check(coeffs, [basis%nactive, nm], "COEFFS")
    call size_check(wfl,  nm, "WFL")
    call size_check(dwfl, nm, "DWFL")
    call size_check(wfr,  nm, "WFR")
    call size_check(dwfr, nm, "DWFR")
    if(basis % nbasis .lt. 2) then
      write(stderr, '("NBASIS: ", I0)') basis%nbasis
      call die("Need at least two B-splines for edge values !")
    endif

    n = basis % nbasis
    kx = basis % kx
    hl = basis % tx(kx + 1) - basis % tx(2)
    hr = basis % tx(n+kx-1) - basis % tx(n)


    wfl = get_active_row(1)
    wfr = get_active_row(n)
    associate(c1 => wfl, cn => wfr)
      c2   = get_active_row(2)   ! second B-spline coefficient
      cnm1 = get_active_row(n-1) ! N-1    B-spline coefficient
      dwfl = (kx-1) * (c2 - c1)   / hl
      dwfr = (kx-1) * (cn - cnm1) / hr
    end associate

    if(.not. basis % do_ecs) return

    dwfr = dwfr * exp(-im * basis%theta)

  contains

    pure function get_active_row(ig) result(row)
      integer, intent(in) :: ig
      complex(dp) :: row(nm)
      integer :: irow
      row = 0
      irow = get_active_row_idx(basis, ig)
      if(irow .eq. 0) return
      row = coeffs(irow, :)
    end function get_active_row

  end subroutine get_edge_vals_cplx

  ! -------------------------------------------------------------------------- !
  pure function get_active_row_idx(basis, ig) result(irow)
    !! Returns the row of coefficients holding B-spline `ig`, or 0
    !! if the B-spline was dropped
    implicit none(type, external)
    type(basis_type), intent(in) :: basis
    integer,          intent(in) :: ig
    integer :: irow
    irow = 0
    if(ig .le. basis%ndropl) return
    if(ig .gt. basis%nbasis - basis%ndropr) return
    irow = ig - basis%ndropl
  end function get_active_row_idx

! ================================================================================================================================ !
end module seecs__basis
! ================================================================================================================================ !
