! ================================================================================================================================ !
module seecs__arrays
  use seecs__kinds,  only: dp
  use seecs__system, only: die, stderr

  implicit none (type, external)

  public
  private :: dp, die, stderr

  interface realloc
    module procedure :: realloc_1d_real
    module procedure :: realloc_1d_cmplx
  end interface realloc

  interface size_check
    module procedure :: size_check_1d
    module procedure :: size_check_2d
  end interface size_check

  interface norm_frob
    module procedure :: norm_frob_i
    module procedure :: norm_frob_r
    module procedure :: norm_frob_c
  end interface norm_frob

! ================================================================================================================================ !
contains
! ================================================================================================================================ !

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  pure subroutine realloc_1d_real(arr, n)
    implicit none (type, external)
    real(dp), intent(inout), allocatable :: arr(:)
    integer,  intent(in)                 :: n
    if(allocated(arr)) then
      if(size(arr, 1) .eq. n) return
      deallocate(arr)
      allocate(arr(n))
      return
    endif
    allocate(arr(n))
  end subroutine realloc_1d_real
  ! ------------------------------------------------------------------------------------------------------------------------------ !
  pure subroutine realloc_1d_cmplx(arr, n)
    implicit none (type, external)
    complex(dp), intent(inout), allocatable :: arr(:)
    integer,  intent(in)                 :: n
    if(allocated(arr)) then
      if(size(arr, 1) .eq. n) return
      deallocate(arr)
      allocate(arr(n))
      return
    endif
    allocate(arr(n))
  end subroutine realloc_1d_cmplx

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  pure subroutine size_check_1d(arr, larr, name)
    !! Check that the size of the array arr is of length larr
    use seecs__system,     only: die
    use seecs__characters, only: i2c => int2char
    implicit none (type, external)
    class(*), intent(in) :: arr(:)
    integer, intent(in) :: larr
    character(*), intent(in) :: name
    if(size(arr, 1) .ne. larr) &
      call die("Array " // name // "(:) " // i2c(shape(arr)) // " must have the shape " // i2c([larr]))
  end subroutine size_check_1d
  ! ------------------------------------------------------------------------------------------------------------------------------ !
  pure subroutine size_check_2d(arr, larr, name)
    !! Check that the size of the array arr is of length larr
    use seecs__system,     only: die
    use seecs__characters, only: i2c => int2char
    implicit none (type, external)
    class(*), intent(in) :: arr(:,:)
    integer, intent(in) :: larr(:)
    character(*), intent(in) :: name
    if(any(shape(arr) .ne. larr)) &
      call die("Array " // name // "(:,:) " // i2c(shape(arr)) // " must have the shape " // i2c(larr))
  end subroutine size_check_2d

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  pure function is_symmetric(A, rtol) result(res)
    !! Determine whether a matrix is symmetric
    use seecs__constants, only: macheps
    class(*), intent(in) :: A(:,:)
      !! The matrix
    real(dp), intent(in), optional :: rtol
      !! The optional relative tolerance, default 1e-10
    logical :: res
    integer :: n, m
    real(dp) :: tol, diff, denom
    tol = 1e-10_dp ; if(present(rtol)) tol = rtol
    res = .false.
    n = size(A, 1)
    m = size(A, 2)
    if(n .ne. m) return
    select type(AA => A)
    type is (integer)
      diff = norm_frob(AA - transpose(AA))
      denom = max(1._dp, norm_frob(AA))
    type is (real(dp))
      diff = norm_frob(AA - transpose(AA))
      denom = max(1._dp, norm_frob(AA))
    type is (complex(dp))
      diff = norm_frob(AA - transpose(AA))
      denom = max(1._dp, norm_frob(AA))
      class default
      call die("I don't know how to determine the symmetry of a matrix of this type.&
        & It should be default integer, real(dp), or complex(dp)")
    end select
    res = diff .le. tol*denom + sqrt(macheps)
  end function is_symmetric

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  pure function norm_frob_i(A) result(res)
    !! Returns the Frobenius norm for a matrix A
    implicit none (type, external)
    integer, intent(in) :: A(:,:)
    real(dp) :: res
    res = sqrt(real(sum(A*A), kind=dp))
  end function norm_frob_i
  ! ------------------------------------------------------------------------------------------------------------------------------ !
  pure function norm_frob_r(A) result(res)
    !! Returns the Frobenius norm for a matrix A
    implicit none (type, external)
    real(dp), intent(in) :: A(:,:)
    real(dp) :: res
    res = sqrt(sum(A*A))
  end function norm_frob_r
  ! ------------------------------------------------------------------------------------------------------------------------------ !
  pure function norm_frob_c(A) result(res)
    !! Returns the Frobenius norm for a matrix A
    implicit none (type, external)
    complex(dp), intent(in) :: A(:,:)
    real(dp) :: res
    res = sqrt(sum(A%re**2 + A%im**2))
  end function norm_frob_c

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  pure subroutine sort_index(vals, idx)
    !! Sort the array vals and return the permutation indices
    implicit none (type, external)
    complex(dp), intent(in)  :: vals(:)
    integer,     intent(out) :: idx(:)
    integer :: i, j, n
    integer :: key
    real(dp) :: targ
    n = size(vals, 1)
    call size_check(idx, n, "IDX")
    do concurrent(i=1:n) ; idx(i) = i ; enddo
    if(n .le. 1) return
    do i = 2, n
      key = idx(i)
      j = i - 1
      targ = vals(key) % re
      do
        if(j .lt. 1) exit
        if(vals(idx(j))%re .le. targ) exit
        idx(j+1) = idx(j)
        j = j - 1
      enddo
      idx(j+1) = key
    enddo
  end subroutine sort_index

! ================================================================================================================================ !
end module seecs__arrays
! ================================================================================================================================ !
