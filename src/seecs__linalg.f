! ================================================================================================================================ !
module seecs__linalg

  use seecs__kinds, only: dp
#ifdef USE_STDLIB_LAPACK
  use stdlib_linalg_lapack, only: dsygvd => stdlib_dsygvd, dsygvx => stdlib_dsygvx, dstev => stdlib_dstev, zgesv => stdlib_zgesv, zgeev => stdlib_zgeev
#endif

  implicit none (type, external)

  public
  private :: dp

#ifndef USE_STDLIB_LAPACK
  interface
    subroutine dsygvd(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, iwork, liwork, info)
      import dp
      implicit none (type, external)
      integer   :: itype
      character :: jobz
      character :: uplo
      integer   :: n
      real(dp)  :: a(lda,*)
      integer   :: lda
      real(dp)  :: b(ldb,*)
      integer   :: ldb
      real(dp)  :: w(*)
      real(dp)  :: work(*)
      integer   :: lwork
      integer   :: iwork(*)
      integer   :: liwork
      integer   :: info
    end subroutine dsygvd
  end interface
  interface
    subroutine dsygvx( itype, jobz, range, uplo, n, a, lda, b, ldb, vl, vu, il, iu, abstol &
                     , m, w, z, ldz , work, lwork, iwork, ifail, info)
      import dp
      implicit none (type, external)
      integer   :: itype
      character :: jobz
      character :: range
      character :: uplo
      integer   :: n
      real(dp)  :: a(lda,*)
      integer   :: lda
      real(dp)  :: b(ldb,*)
      integer   :: ldb
      real(dp)  :: vl
      real(dp)  :: vu
      integer   :: il
      integer   :: iu
      real(dp)  :: abstol
      integer   :: m
      real(dp)  :: w(*)
      real(dp)  :: z(ldz,*)
      integer   :: ldz
      real(dp)  :: work(*)
      integer   :: lwork
      integer   :: iwork(*)
      integer   :: ifail(*)
      integer   :: info
    end subroutine dsygvx
  end interface
  interface
    subroutine dstev(jobz, n, d, e, z, ldz, work, info)
      import dp
      implicit none (type, external)
      character :: jobz
      integer   :: n
      real(dp)  :: d(*)
      real(dp)  :: e(*)
      real(dp)  :: z(ldz,*)
      integer   :: ldz
      real(dp)  :: work(*)
      integer   :: info
    end subroutine dstev
  end interface
  interface
    subroutine zgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
      import dp
      implicit none (type, external)
      integer     :: n
      integer     :: nrhs
      complex(dp) :: a(lda, *)
      integer     :: lda
      integer     :: ipiv(*)
      complex(dp) :: b(ldb, *)
      integer     :: ldb
      integer     :: info
    end subroutine zgesv
  end interface
  interface
    subroutine zgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
      import dp
      implicit none (type, external)
      character   :: jobvl
      character   :: jobvr
      integer     :: n
      complex(dp) :: a(*)
      integer     :: lda
      complex(dp) :: w(*)
      complex(dp) :: vl(ldvl, *)
      integer     :: ldvl
      complex(dp) :: vr(ldvr, *)
      integer     :: ldvr
      complex(dp) :: work(*)
      integer     :: lwork
      real(dp)    :: rwork(*)
      integer     :: info
    end subroutine zgeev
  end interface
#endif

! ================================================================================================================================ !
end module seecs__linalg
! ================================================================================================================================ !
