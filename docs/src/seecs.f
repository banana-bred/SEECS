! ================================================================================================================================ !
module seecs

  use seecs__drivers, only: rvsolve, solve_curve
  use seecs__basis,   only: basis_type, make_basis, evaluate_wf, get_edge_vals &
                          , get_nodes_and_weights, build_overlap_matrix

  implicit none (type, external)

  private

  public :: rvsolve

  public :: basis_type
  public :: make_basis
  public :: solve_curve
  public :: evaluate_wf
  public :: get_edge_vals
  public :: get_nodes_and_weights
  public :: build_overlap_matrix

! ================================================================================================================================ !
end module seecs
! ================================================================================================================================ !
