! ================================================================================================================================ !
module seecs__splines
  !! General splines module

  use seecs__kinds,              only: dp
  use seecs__bspline_sub_module, only: db1ink, db1val, dintrv, dbspvd

  implicit none (type, external)

  public
  private :: dp

  type spline_data_type
    integer :: nx = 0
      !! The number of interpolation points in \(x\)
    integer :: kx
      !! The B-spline order (k = p+1)
    integer :: inbvx
      !! Initialization parameter that should not be changed by the user
    real(dp), allocatable :: tx(:)
      !! Sequence of knots defining the piecewise polynomial representing the potential
    real(dp), allocatable :: bcoef(:)
      !! The B-spline coefficients computed by [[db1ink]]
  end type spline_data_type

! ================================================================================================================================ !
contains
! ================================================================================================================================ !

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine build_knots(xmin, xmax, kx, nelem, tx, nbasis)
    !! Build clamped B-spline knots on [xmin,xmax]
    use seecs__system, only: die
    implicit none (type, external)
    real(dp), intent(in) :: xmin, xmax
      !! Interval endpoints
    integer, intent(in) :: kx
      !! The spline order
    integer, intent(in) :: nelem
      !! The number of knot spans in [xmin,xmax]
    real(dp), intent(out), allocatable :: tx(:)
      !! The knot vector
    integer, intent(out) :: nbasis
      !! The number of basis elements, nelem + (kx - 1)
    integer :: i
    integer :: nknots
    real(dp) :: hx
    if(nelem .lt. 1)    call die("Must have at least one knot span")
    if(xmax  .le. xmin) call die("Must have xmin < xmax")
    if(kx .lt. 1) call die("The order kx must be > 0")
    nknots = nelem + 2*kx - 1
    nbasis = nelem + kx - 1
    allocate(tx(nknots))
    ! -- xmin
    tx(1:kx)= xmin
    ! -- xmax
    tx(nknots-kx+1:nknots) = xmax
    if(nelem .eq. 1) return
    ! -- (xmin,xmax)
    hx = (xmax - xmin) / nelem
    do i=1,nelem-1 ; tx(kx + i) = xmin + hx*i ; enddo
  end subroutine build_knots

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine gauss_legendre(n, x, w)
    !! n-point Golub-Welsch Gauss-Legendre quadrature on [-1,1]
    use seecs__system, only: die
    use seecs__linalg, only: dstev
    implicit none (type, external)
    integer, intent(in) :: n
    real(dp), intent(inout) :: x(n), w(n)
      ! -- dstev variables
      integer               :: info
      real(dp), allocatable :: e(:)
      real(dp), allocatable :: J(:,:)
      real(dp), allocatable :: work(:)
    integer :: i
    if(n.lt.1) call die("Need n >= 1")
    allocate(e(n-1), J(n,n), work(2*n-2))
    ! -- build diagonal (x) and off-diagonal (e)
    x = 0 ; do i=1,n-1 ; e(i) = i / sqrt(real(4*i*i - 1, kind=dp)) ; enddo
    call dstev('V', n, x, e, J, n, work, info)
    ! -- weights
    do i=1,n ; w(i) = 2*J(1,i)**2 ; enddo
    deallocate(e, J, work)
  end subroutine gauss_legendre

! ================================================================================================================================ !
end module seecs__splines
! ================================================================================================================================ !
