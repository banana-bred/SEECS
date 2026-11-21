! ================================================================================================================================ !
module seecs__kinds

  use iso_fortran_env, only: real64

  public
  private :: real64

  ! integer, parameter, public :: sp = selected_real_kind(6)
  ! integer, parameter, public :: dp = selected_real_kind(15)
  integer, parameter, public :: dp = real64
  ! integer, parameter, public :: xp = selected_real_kind(18)
  ! integer, parameter, public :: qp = selected_real_kind(33)

! ================================================================================================================================ !
end module seecs__kinds
! ================================================================================================================================ !
