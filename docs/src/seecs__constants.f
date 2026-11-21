! ================================================================================================================================ !
module seecs__constants

  use seecs__kinds, only: dp

  implicit none (type, external)

  public
  private :: dp

  real(dp),    parameter :: zero  = 0.0_dp
  real(dp),    parameter :: one   = 1.0_dp
  real(dp),    parameter :: two   = 2.0_dp
  real(dp),    parameter :: pi = acos(-1.0_dp)
  complex(dp), parameter :: im = (zero, one)
    !! $\sqrt{-1}$

  real(dp), parameter :: macheps = epsilon(1._dp)
    !! Machine epsilon

  ! -- ASCII constants
  integer, parameter :: uppercase_a = ichar('A')
  integer, parameter :: uppercase_z = ichar('Z')

! ================================================================================================================================ !
end module seecs__constants
! ================================================================================================================================ !
