! ================================================================================================================================ !
program test_seecs
  !! Test numerical solutions against identities and anlytic results

  use seecs__kinds,     only: dp
  use seecs__system,    only: stdout
  use seecs__constants, only: pi
  use seecs,            only: rvsolve, basis_type, make_basis, solve_curve, evaluate_wf, get_edge_vals&
                            , get_nodes_and_weights, build_overlap_matrix

  implicit none(type, external)

  ! -- an H₂-like Morse potential
  real(dp), parameter :: mu  = 918.0764_dp !! reduced mass
  real(dp), parameter :: De1 = 0.1746_dp   !! well depth, 4.75 eV
  real(dp), parameter :: a1  = 1.02764_dp  !! range parameter
  real(dp), parameter :: Re1 = 1.40201_dp  !! equilibrium distance
  ! -- shallower Morse potential
  real(dp), parameter :: De2 = 0.1200_dp   !! well depth, 3.27 eV
  real(dp), parameter :: a2  = 0.90000_dp   !! range parameter
  real(dp), parameter :: Re2 = 1.60000_dp  !! equilibrium distance
  ! -- R-grid
  real(dp), parameter :: rlo = 0.0_dp, rhi = 12.0_dp
  integer,  parameter :: nR = 1200

  ! -- tolerances
  real(dp), parameter :: tol_exact = 1e4_dp * epsilon(1.0_dp)
    !! identities
  real(dp), parameter :: tol_basis = 1e-8_dp
    !! approximations that converge

  integer :: nfail = 0

  interface relerr
    procedure :: relerr0d
    procedure :: relerr1d
  end interface relerr

  write(stdout,*)
  write(stdout, '("Testing SEECS")')
  write(stdout,*)

  call test_quad
  call test_morse
  call test_sho
  call test_rvsolve
  call test_logderivative
  call test_get_edge_vals
  call test_fc
  call test_complex_with_and_without_ecs
  call test_complex_robin_condition
  call test_nstates

  if(nfail .gt. 0) then
    write(stdout, '(I0, " test(s) FAILED")') nfail
    error stop
  endif
  write(stdout, *)
  write(stdout, '(A)') "all checks PASSED 😇"
  write(stdout, *)

! ================================================================================================================================ !
contains
! ================================================================================================================================ !

  ! ---------------------------------------------------------------------------------------------- !
  subroutine check(name, err, tol)
    character(*), intent(in) :: name
    real(dp),     intent(in) :: err, tol
    integer, parameter :: col = 60
    integer :: i, width
    character(4) :: passfail
    passfail = "PASS"
    ! -- NaNs should fail to, so we don't compare err > tol
    if(.not. (err .le. tol)) then
      passfail = "FAIL"
      nfail = nfail + 1
    endif
    ! -- count displayed characters instead of bytes
    width = count([(iand(ichar(name(i:i)), 192) .ne. 128, i=1, len(name))])
    write(stdout, '(2X, A4, 2X, A, A, "err = ", ES9.2, "  tol = ", ES9.2)') &
      passfail, name, repeat(" ", max(1, col-width)), err, tol
  end subroutine check

  ! ---------------------------------------------------------------------------------------------- !
  subroutine check_true(name, condition)
    !! For tests with no error size, just pass/fail
    character(*), intent(in) :: name
    logical, intent(in) :: condition
    character(4) :: passfail
    passfail = "PASS"
    if(.not. condition) then
      passfail = "FAIL"
      nfail = nfail + 1
    endif
    write(stdout, '(2X, A4, 2X, A)') passfail, name
  end subroutine check_true

  ! ---------------------------------------------------------------------------------------------- !
  pure function relerr0d(x, ref) result(res)
    !! max|x-ref relative to max|ref|
    real(dp), intent(in) :: x, ref
    real(dp) :: res
    res = abs(x-ref) / max(abs(ref), tiny(1.0_dp))
  end function relerr0d

  ! ---------------------------------------------------------------------------------------------- !
  pure function relerr1d(x, ref) result(res)
    !! max|x-ref relative to max|ref|
    real(dp), intent(in) :: x(:), ref(:)
    real(dp) :: res
    res = maxval(abs(x-ref)) / max(maxval(abs(ref)), tiny(1.0_dp))
  end function relerr1d

  ! ---------------------------------------------------------------------------------------------- !
  pure elemental function morse(R, De, a, Re) result(res)
    real(dp), intent(in) :: R, De, a, Re
    real(dp) :: res
    res = De * (1 - exp(-a*(R - Re)))**2
  end function morse

  ! ---------------------------------------------------------------------------------------------- !
  pure elemental function morse_nrg(n, De, a) result(res)
    integer,  intent(in) :: n
    real(dp), intent(in) :: De, a
    real(dp) :: res
    real(dp) :: w
    w = a * sqrt(2*De/mu)
    res = w * (n + 0.5_dp) - (w*(n + 0.5_dp))**2 / (4.0_dp*De)
  end function morse_nrg

  ! ---------------------------------------------------------------------------------------------- !
  pure function linspace(a, b, n) result(res)
    real(dp), intent(in) :: a, b
    integer,  intent(in) :: n
    real(dp) :: res(n)
    integer  :: i
    res(1) = a
    res(n) = b
    res(2:n-1) = [( a + (b-a) * real(i-1, kind=dp)/real(n-1, kind=dp), i=2, n-1 )]
  end function linspace

  ! ---------------------------------------------------------------------------------------------- !
  subroutine test_quad
    type(basis_type) :: basis
    real(dp), parameter   :: rmin = 1.0_dp, rmax=4.0_dp
    real(dp), allocatable :: Rq(:), wq(:), S(:,:)
    call make_basis(basis, rmin, rmax, 5, 30, 0, 0)
    call get_nodes_and_weights(basis, Rq, wq)
    call check("quadrature: Σ weights = box length", relerr(sum(wq), rmax-rmin), tol_exact)
    call check("quadrature: ∫ R⁴ dR", relerr(sum(wq*Rq**4), (rmax**5 - rmin**5)/5.0_dp), tol_exact)
    ! -- f(R) = 1 -> ∫ B_i(R) B_j(R) dwfr
    call build_overlap_matrix(basis, 0*Rq + 1.0_dp, S)
    call check("B-spline overlap integral", relerr(sum(S), rmax-rmin), tol_exact)
  end subroutine test_quad

  ! ---------------------------------------------------------------------------------------------- !
  subroutine test_morse
    type(basis_type) :: basis
    real(dp) :: R(nR)
    real(dp), allocatable :: E(:), C(:,:)
    integer, parameter :: nlo=0, nhi=14
    integer  :: n
    R = linspace(rlo, rhi, nR)
    call make_basis(basis, rlo, rhi, 8, 300, 1, 1)
    call solve_curve(basis, R, morse(R, De1, a1, Re1), mu, 0, E, C)
    call check( "Morse potential:"&
              , relerr(E(1:nhi-nlo+1), [(morse_nrg(n, De1, a1), n=nlo, nhi)]), tol_basis)
  end subroutine test_morse

  ! ---------------------------------------------------------------------------------------------- !
  subroutine test_sho
    type(basis_type) :: basis
    real(dp), parameter :: w = 0.02_dp, m = 1000.0_dp, Re = 2.0_dp
    integer,  parameter :: nRvals = 1000, nlo=0, nhi=10
    real(dp), parameter :: R1 = 0.0_dp, R2 = 4.0_dp
    real(dp) :: R(nRvals)
    real(dp), allocatable :: E(:), C(:,:)
    integer :: n
    R = linspace(R1, R2, nRvals)
    call make_basis(basis, R1 + 0.1_dp, R2 - 0.1_dp, 8, 200, 1, 1)
    call solve_curve(basis, R, 0.5_dp*m*w*w*(R - Re)**2, m, 0, E, C)
    call check( "SHO potential:"&
              , relerr(E(1:nhi-nlo+1), [(w*(n+0.5_dp), n=nlo, nhi)]), tol_basis)
  end subroutine test_sho

  ! ---------------------------------------------------------------------------------------------- !
  subroutine test_rvsolve
    !! RVSOLVE just evaluates the wavefunctions and doesn't care about returning B-spline
    !! information. What a shame. But maybe that's all you need ? It should give the same energies
    !! and wavefunctions as SOLVE_CURVE
    integer, parameter :: nwf = 8, nRvals = 200, kx = 6, nelem = 150
    type(basis_type) :: basis
    real(dp), dimension(nRvals)      :: R, V, Rwf
    real(dp), dimension(nRvals, nwf) :: wf, wf2
    real(dp), dimension(nwf)         :: E, brv
    real(dp), allocatable :: E2(:), C(:,:), Rq(:), wq(:), W(:,:)
    integer :: iv
    R = linspace(rlo, rhi, nRvals)
    V = morse(R, De1, a1, Re1)
    ! -- just give me Ψ(R) !!
    call rvsolve(R, V, 0, kx, nelem, mu, 1, 1, nwf, wf, E, brv, nRvals, Rwf)
    ! -- give me the splines !!
    call make_basis(basis, rlo, rhi, kx, nelem, 1, 1)
    call solve_curve(basis, R, V, mu, 0, E2, C)
    call evaluate_wf(basis, C(:, 1:nwf), Rwf, wf2)
    ! -- compare
    call check("rvsolve vs solve_curve energies",      relerr(E, E2(1:nwf)),   tol_exact)
    call check("rvsolve vs solve_curve wavefunctions", maxval(abs(wf - wf2)), tol_exact)
    ! -- Bv = <v|1/(2μR²)|v>
    call get_nodes_and_weights(basis, Rq, wq)
    call build_overlap_matrix(basis, 1/(2*mu*Rq**2), W)
    call check("rvsolve B_v vs <v|1/(2μR²)|v>", &
               relerr(brv, [(dot_product(C(:, iv), matmul(W, C(:, iv))), iv=1, nwf)]), tol_exact)
  end subroutine test_rvsolve

  ! ---------------------------------------------------------------------------------------------- !
  subroutine test_logderivative
    !! Free particle wavefunction on [0,L] with ψ(0) = 0 should give sin(kR) or sin(ikR), where
    !! the logderivative specifies k
    real(dp), parameter :: L = 10.0_dp, m = 1.0_dp
    real(dp), parameter :: bvals(*) = [0.0_dp, -0.75_dp, 0.34_dp]
    integer,  parameter :: nwf = 8, nRvals = 100
    type(basis_type) :: basis
    real(dp) :: errq, erre, k, kL
    real(dp), dimension(nRvals)  :: R(nRvals), V(nRvals)
    real(dp), dimension(nwf) :: wfl, dwfl, wfr, dwfr
    real(dp), allocatable :: E(:), C(:,:)
    integer :: ib, n
    character(10) :: clogder

    R = linspace(0.0_dp, L, nRvals)
    V = 0.0_dp
    call make_basis(basis, 0.0_dp, L, 8, nRvals-1, 1, 0)

    ! -- no logder given, keep right edge Bspline -> Neumann BC (ψ'=0)
    call solve_curve(basis, R, V, m, 0, E, C)
    call check("natural Neumann BC", relerr(E(1:nwf), [(((n - 0.5_dp)*pi/L)**2/(2*m), n=1, nwf)]), tol_basis)

    do ib = 1, size(bvals, 1)
      call solve_curve(basis, R, V, m, 0, E, C, br=-bvals(ib))
      call get_edge_vals(basis, C(:, 1:nwf), wfl, dwfl, wfr, dwfr)
      errq = 0
      do n = 1, nwf
        if(E(n) .gt. 0) then
          k = sqrt(2*m*E(n))
          kl = k*L
          errq = max(errq, abs(k*cos(kl) - bvals(ib)*sin(kl)) / max(k, abs(bvals(ib))))
        else
          k = sqrt(-2*m*E(n))
          kl = k*l
          errq = max(errq, abs(k*cosh(kl) - bvals(ib)*sinh(kl)) / (cosh(kl)*max(k, abs(bvals(ib)))))
        endif
      enddo
      erre = maxval(abs(dwfr - bvals(ib)*wfr))
      write(clogder, '(F6.3)') bvals(ib)
      call check("log-derivative b = " // trim(adjustl(clogder)) // " quantization",  errq, tol_basis)
      call check("log-derivative b = " // trim(adjustl(clogder)) // " ψ' - bψ at edge", erre, tol_basis)
    enddo

    call check_true("log-derivative b = 0.34 supports exactly one state below 0", E(1) .lt. 0 .AND. E(2) .gt. 0)

  end subroutine test_logderivative

  ! ---------------------------------------------------------------------------------------------- !
  subroutine test_get_edge_vals
    !! Edge values from the coefficients must match those from direct wavefunction evaluation at box edges
    integer, parameter :: nwf = 6
    type(basis_type) :: basis
    real(dp) :: R(nR), wf(2, nwf), dwf(2, nwf)
    real(dp), dimension(nwf) :: wfl, dwfl, wfr, dwfr
    real(dp), allocatable :: E(:), C(:,:)
    real(dp) :: b = 1.5_dp
    R = linspace(rlo, rhi, nR)
    call make_basis(basis, 1.0_dp, 2.2_dp, 7, 400, 0, 1)
    call solve_curve(basis, R, morse(R, De1, a1, Re1), mu, 0, E, C, bl=-b)
    call get_edge_vals(basis, C(:, 1:nwf), wfl, dwfl, wfr, dwfr)
    call evaluate_wf(basis, C(:, 1:nwf), [1.0_dp, 2.2_dp], wf, dwf)
    call check("edge values: ψ(Rmin),  ψ(Rmax)", max(maxval(abs(wfl - wf(1,:))), maxval(abs(wfr - wf(2,:)))), tol_exact)
    call check("edge values: ψ'(Rmin), ψ'(Rmax)" &
      , max(relerr(dwfl, dwf(1,:)), relerr(dwfr, dwf(2,:))), tol_exact)
    call check_true("edge values: Dirichlet BC exactly", all(wfr .eq. 0.0_dp))
    call check("edge values: log-derivative at Rmin", maxval(abs(dwfl + b*wfl)), tol_basis)
  end subroutine test_get_edge_vals

  ! ---------------------------------------------------------------------------------------------- !
  subroutine test_fc
    !! Franck-Condon factors for two curves in one basis
    !!   Σ_n |<0|n>|² E_n = E_0 + <0|V_a - V_x|0>
    type(basis_type) :: basis
    real(dp) :: R(nR)
    real(dp), allocatable :: E1(:), C1(:,:), E2(:), C2(:,:), S(:,:), dV(:,:), FC(:,:), Rq(:), wq(:), on(:,:)
    real(dp) :: lhs, rhs
    integer, parameter :: nwf = 20
    integer  :: i
    R = linspace(rlo, rhi, nR)
    call make_basis(basis, rlo, rhi, 8, 300, 1, 1)
    call solve_curve(basis, R, morse(R, De1, a1, Re1), mu, 0, E1, C1)
    call solve_curve(basis, R, morse(R, De2, a2, Re2), mu, 0, E2, C2)
    call get_nodes_and_weights(basis, Rq, wq)
    call build_overlap_matrix(basis, 0*Rq + 1.0_dp, S)
    call build_overlap_matrix(basis, morse(Rq, De2, a2, Re2) - morse(Rq, De1, a1, Re1), dV)

    on =  matmul(transpose(C1(:, 1:nwf+1)), matmul(S, C1(:, 1:nwf+1)))
    do i = 1, nwf+1
      on(i,i) = on(i,i) - 1.0_dp
    enddo
    call check("Franck-Condon: states are orthonormal w.r.t. S", maxval(abs(on)), tol_exact)
    FC = matmul(transpose(C1(:,1:1)), matmul(S, C2))
    call check("Franck-Condon: closure", relerr(sum(FC(1,:)**2), 1.0_dp), tol_exact)

    lhs = sum(FC(1,:)**2 * E2)
    rhs = E1(1) + dot_product(C1(:,1), matmul(dV, C1(:,1)))
    call check("Franck-Condon: E-weighted sum", relerr(lhs, rhs), tol_exact)
  end subroutine test_fc

  ! ---------------------------------------------------------------------------------------------- !
  subroutine test_complex_with_and_without_ecs

    integer, parameter :: nwf = 6
    type(basis_type) :: basis, basis_ecs
    real(dp) :: R(nR), V(nR), Rg(3)
    real(dp),    allocatable :: E(:), C(:,:), Rq(:), wq(:)
    complex(dp), allocatable :: Ec(:), Cc(:,:), Ee(:), Ce(:,:), zq(:), S(:,:)
    complex(dp) :: wf(3,nwf), dwf(3,nwf), phase
    real(dp) :: wfr(3, nwf), dwfr(3, nwf)
    integer  :: n

    R = linspace(rlo, rhi, nR)
    V = morse(R, De1, a1, Re1)

    ! -- complex, no ECS == real
    call make_basis(basis, rlo, rhi, 8, 200, 1, 1)
    call solve_curve(basis, R, V, mu, 0, E,  C)
    call solve_curve(basis, R, V, mu, 0, Ec, Cc)
    call check("complex (no ECS) vs real solvers should be equal", relerr(abs(Ec(1:nwf) - E(1:nwf)) + E(1:nwf), E(1:nwf)), tol_exact)

    ! -- bound states don't change under ECS
    call make_basis(basis_ecs, rlo, rhi, 8, 200, 1, 1, R0 = 5.0_dp, theta = 10.0_dp*pi/180.0_dp)
    call solve_curve(basis_ecs, R, V, mu, 0, Ee, Ce)
    call check( "ECS: bound levels match analytic" &
              , maxval(abs(Ee(1:nwf) - [( morse_nrg(n, De1, a1), n=0, nwf-1 )])) / morse_nrg(nwf-1, De1, a1)&
             , tol_basis)

    call get_nodes_and_weights(basis_ecs, Rq, wq, zq)
    call build_overlap_matrix(basis_ecs, 0*zq + (1.0_dp, 0.0_dp), S)
    call check( "ECS: complex-product normalization (c^T S C)" &
              , maxval([(abs(sum(Ce(:,n) * matmul(S, Ce(:,n))) - 1), n=1, nwf)]), tol_exact)
    phase = exp(cmplx(0, 10._dp*pi/180.0_dp, kind=dp))
    call check("ECS: contour length", abs(sum(wq*merge(phase, cmplx(1, 0, kind=dp), Rq .gt. basis_ecs % R0)) &
      - (basis_ecs % R0 - rlo + (rhi - basis_ecs % R0)*phase)), tol_exact)

    ! -- agreement below R0
    Rg = [1.0_dp, 1.5_dp, 2.5_dp]
    call evaluate_wf(basis,     C(:, 1:nwf),  Rg, wfr, dwfr)
    call evaluate_wf(basis_ecs, Ce(:, 1:nwf), Rg, wf,  dwf)
    call check("ECS: |ψ|  for R < R0 matches the real states", maxval(abs(abs(wf)  - abs(wfr))),  tol_basis)
    call check("ECS: |ψ'| for R < R0 matches the real states", relerr(reshape(abs(dwf), [3*nwf]), reshape(abs(dwfr), [3*nwf])), tol_basis)

  end subroutine test_complex_with_and_without_ecs

  ! ---------------------------------------------------------------------------------------------- !
  subroutine test_complex_robin_condition
    !! Free-particle with the outgoing-wave Robin BC, i.e. br = -i k0 at Rmax.
    !! With and without ECS
    real(dp), parameter :: L = 10.0_dp, m = 1.0_dp, k0 = 2.0_dp
    integer, parameter :: nwf = 10, nRvals = 100
    type(basis_type) :: basis, basis_ecs
    real(dp) :: R(nRvals), V(nRvals)
    complex(dp), dimension(nwf) :: wfl, dwfl, wfr, dwfr
    complex(dp), allocatable :: E(:), C(:,:)
    complex(dp) :: br
    R = linspace(0.0_dp, L, nRvals)
    V = 0.0_dp
    br = cmplx(0, -k0, kind=dp)
    call make_basis(basis, 0.0_dp, L, 8, nRvals, 1, 0)
    call solve_curve(basis, R, V, m, 0, E, C, br=br)
    call get_edge_vals(basis, C(:, 1:nwf), wfl, dwfl, wfr, dwfr)
    call check("complex logderivative BC: ψ' + bψ at edge", maxval(abs(dwfr + br*wfr)), tol_basis)
    call check_true("complex logderivative BC: outgoing wave gives E%im < 0", all(E(1:nwf)%im .lt. 0))
    call make_basis(basis_ecs, 0.0_dp, L, 8, 2*nRvals, 1, 0, R0 = 6.0_dp, theta = 0.2_dp)
    call solve_curve(basis_ecs, R, V, m, 0, E, C, br=br, do_warn = .false.)
    call get_edge_vals(basis_ecs, C(:, 1:nwf), wfl, dwfl, wfr, dwfr)
    call check("complex logderivative BC (ECS): dψ/dz + bψ at edge", maxval(abs(dwfr + br*wfr)), tol_basis)
  end subroutine test_complex_robin_condition

  ! ---------------------------------------------------------------------------------------------- !
  subroutine test_nstates
    !! Asking for lowest NSTATES must give same states as solving the whole thing
    integer, parameter :: nst = 12
    type(basis_type) :: basis, basis_ecs
    real(dp) :: R(nR), V(nR)
    real(dp),    allocatable :: E(:),  C(:,:),  Es(:),  Cs(:,:)
    complex(dp), allocatable :: Ec(:), Cc(:,:), Ecs(:), Ccs(:,:)
    integer :: iv

    R = linspace(rlo, rhi, nR)
    V = morse(R, De1, a1, Re1)

    ! -- real
    call make_basis(basis, rlo, rhi, 8, 300, 1, 1)
    call solve_curve(basis, R, V, mu, 0, E,  C)
    call solve_curve(basis, R, V, mu, 0, Es, Cs, nstates=nst)
    call check_true("nstates: returns the requested number of states", size(Es) .eq. nst .AND. all(shape(Cs) .eq. [basis%nactive, nst]))
    call check("nstates: energies match the full solution",     relerr(Es, E(1:nst)),              tol_exact)
    call check("nstates: coefficients match the full solution", maxval(abs(Cs - C(:, 1:nst))),     tol_exact)
    call check_true( "wf sign convention: states start out positive at small R" &
                   , all([( first_significant(C(:, iv)) .gt. 0, iv = 1, 40 )]))

    ! -- complex
    call make_basis(basis_ecs, rlo, rhi, 8, 200, 1, 1, R0 = 5.0_dp, theta = 10.0_dp*pi/180.0_dp)
    call solve_curve(basis_ecs, R, V, mu, 0, Ec,  Cc)
    call solve_curve(basis_ecs, R, V, mu, 0, Ecs, Ccs, nstates=nst)
    ! -- it should be exactly the same output because there is no shortcut for complex
    call check("nstates (ECS): energies match the full solution",     maxval(abs(Ecs - Ec(1:nst))),    0.0_dp)
    call check("nstates (ECS): coefficients match the full solution", maxval(abs(Ccs - Cc(:, 1:nst))), 0.0_dp)
  end subroutine test_nstates

  ! ---------------------------------------------------------------------------------------------- !
  pure function first_significant(c) result(res)
    !! The first coefficient of a state that is not numerical noise
    real(dp), intent(in) :: c(:)
    real(dp) :: res
    integer :: i
    res = 0.0_dp
    do i = 1, size(c, 1)
      if(abs(c(i)) .le. sqrt(epsilon(1.0_dp)) * maxval(abs(c))) cycle
      res = c(i)
      return
    enddo
  end function first_significant

! ================================================================================================================================ !
end program test_seecs
! ================================================================================================================================ !
