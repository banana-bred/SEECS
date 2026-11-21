! ================================================================================================================================ !
program seecs_program
  !! solve the (rovibrational) Schroedinger Equation with optional Exterior Complex Scaling
  !! Here's the gist of this program:
  !!   1. read namelist & potential
  !!   2. build basis
  !!   3. solve !
  !!   4. evaluate
  !!   5. evaluate

  use seecs__kinds,      only: dp
  use seecs__system,     only: die, stdin, stderr, stdout
  use seecs__units,      only: convert_energy, convert_length, convert_mass, convert_brot
  use seecs, only: basis_type, make_basis, solve_curve, evaluate_wf, get_edge_vals &
                 , get_nodes_and_weights, build_overlap_matrix

  implicit none (type, external)

  real(dp), parameter :: UNSET = -huge(1.0_dp)

  type config_type
    !! Global configuration type
    integer  :: k, nelem, ndropl, ndropr, jrot, nwf, nR_wf
    logical  :: do_ecs
    real(dp) :: redmass, theta, R0, rmin, rmax, box_rmin, box_rmax
    real(dp), allocatable :: bl, br
      !! unallocated -> not given
    character(:), allocatable :: potential_input_file, rgrid_input_file
    character(:), allocatable :: energies_output_file, wfs_output_file
    character(:), allocatable :: dwfs_output_file, edges_output_file, basis_output_file
    character(:), allocatable :: munits_in, eunits_in, runits_in
    character(:), allocatable :: bunits_out, eunits_out, runits_out
  end type config_type

  integer :: nrvals, nwf, iv
  real(dp) :: bohr_per_unit
  real(dp),    allocatable :: rvals(:), vvals(:), R_wf(:), Rq(:), wq(:)
  real(dp),    allocatable :: energies_real(:), coeffs_real(:,:)
  complex(dp), allocatable :: bl, br, zq(:), W(:,:)
  complex(dp), allocatable :: energies(:), coeffs(:,:), brv(:), wfs(:,:), dwfs(:,:)
  complex(dp), allocatable :: wfl(:), dwfl(:), wfr(:), dwfr(:)

  type(config_type) :: cfg
  type(basis_type)  :: basis

  ! -- input
  call read_namelist(stdin, cfg)
  call read_potential(cfg%potential_input_file, rvals, vvals)

  nrvals = size(rvals, 1)
  nwf    = cfg%nwf

  ! -- convert inputs to au
  call convert_mass(cfg%redmass, cfg%munits_in, "au")
  call convert_length(rvals,     cfg%runits_in, "au")
  call convert_energy(vvals,     cfg%eunits_in, "au")
  if(cfg%do_ecs) call convert_length(cfg%R0, cfg%runits_in, "au")

  ! -- box defaults to the extend of the potential grid, but it doesn't have to
  call resolve_length(cfg%box_rmin, rvals(1),      cfg%runits_in)
  call resolve_length(cfg%box_rmax, rvals(nrvals), cfg%runits_in)

  ! -- logderivatives are inverse lengths
  bohr_per_unit = 1.0_dp
  call convert_length(bohr_per_unit, cfg%runits_in, "au")
  if(allocated(cfg%bl)) cfg%bl = cfg%bl / bohr_per_unit
  if(allocated(cfg%br)) cfg%br = cfg%br / bohr_per_unit

  ! -- basis and eval grid
  if(cfg%do_ecs) then
    call make_basis(basis, cfg%box_rmin, cfg%box_rmax, cfg%k, cfg%nelem, cfg%ndropl, cfg%ndropr, cfg%R0, cfg%theta)
    write(stdout, '(A, ES30.20, A, ES30.20, A)') &
      "ECS scaling radius: asked for R0 = ", cfg%R0, " bohr, but got snapped to the knot at R0 =", basis%R0, " bohr"
  else
    call make_basis(basis, cfg%box_rmin, cfg%box_rmax, cfg%k, cfg%nelem, cfg%ndropl, cfg%ndropr)
  endif

  if(nwf .gt. basis%nactive) then
    write(stderr, '("NWF:     ", I0)') nwf
    write(stderr, '("NACTIVE: ", I0)') basis%nactive
    call die("B-spline basis is smaller than the requested number of wavefunctions !")
  endif

  call build_eval_grid(cfg, R_wf)

  ! -- solve, keep lowest NWF states
  if(cfg%do_ecs) then
    if(allocated(cfg%bl)) bl = cmplx(cfg%bl, kind=dp)
    if(allocated(cfg%br)) br = cmplx(cfg%br, kind=dp)
    call solve_curve(basis, rvals, vvals, cfg%redmass, cfg%jrot, energies, coeffs, bl, br, nstates=nwf)
  else
    call solve_curve(basis, rvals, vvals, cfg%redmass, cfg%jrot, energies_real, coeffs_real, cfg%bl, cfg%br, nstates=nwf)
    energies = cmplx(energies_real, kind=dp)
    coeffs   = cmplx(coeffs_real,   kind=dp)
  endif

  ! -- other derived quantities
  allocate(wfs(size(R_wf, 1), nwf), dwfs(size(R_wf, 1), nwf))
  call evaluate_wf(basis, coeffs, R_wf, wfs, dwfs)

  allocate(wfl(nwf), dwfl(nwf), wfr(nwf), dwfr(nwf))
  call get_edge_vals(basis, coeffs, wfl, dwfl, wfr, dwfr)

  ! -- rotational constants
  call get_nodes_and_weights(basis, Rq, wq, zq)
  call build_overlap_matrix(basis, 1.0_dp/(2.0_dp*cfg%redmass*zq**2), W)
  brv = [( sum(coeffs(:,iv) * matmul(W, coeffs(:, iv))), iv=1, nwf )]

  ! -- output
  if(len(cfg%basis_output_file) .gt. 0) call write_basis(cfg%basis_output_file, basis, coeffs, cfg%do_ecs)
  if(len(cfg%edges_output_file) .gt. 0) call write_edges(cfg%edges_output_file, basis, wfl, dwfl, wfr, dwfr, cfg%do_ecs)

  call convert_length(R_wf,     "au", cfg%runits_out)
  call convert_energy(energies, "au", cfg%eunits_out)
  call convert_brot(brv,        "au", cfg%bunits_out)
  call write_energies(cfg%energies_output_file, energies, brv, cfg%jrot, cfg%eunits_out, cfg%bunits_out, cfg%do_ecs)
  call write_wfs(cfg%wfs_output_file, R_wf, wfs, cfg%runits_out, cfg%do_ecs, "ψ")
  if(len(cfg%dwfs_output_file) .gt. 0) call write_wfs(cfg%dwfs_output_file, R_wf, dwfs, cfg%runits_out, cfg%do_ecs, "ψ'")

! ================================================================================================================================ !
contains
! ================================================================================================================================ !

  ! -----------------------------------------------------------------------------------------------!
  subroutine resolve_length(x, default, units_in)
    !! Convert a length to au; give unset optionals their default values
    implicit none(type, external)
    real(dp), intent(inout) :: x
    real(dp), intent(in) :: default
    character(*), intent(in) :: units_in
    if(x .eq. UNSET) then
      x = default
    else
      call convert_length(x, units_in, "au")
    endif
   end subroutine resolve_length

  ! -----------------------------------------------------------------------------------------------!
  subroutine build_eval_grid(cfg, R_wf)
    !! Build the grid on which ψ and ψ' are evaluated and written, in au.
    !! Read RGRID_INPUT_FILE if given, otherwise just use uniform spacing on [RMIN,RMAX]

    implicit none(type, external)

    type(config_type),    intent(inout) :: cfg
    real(dp), allocatable, intent(out)  :: R_wf(:)

    integer :: i
    real(dp), allocatable :: columns(:,:)

    if(len(cfg%rgrid_input_file) .gt. 0) then
      call read_columns(cfg%rgrid_input_file, 1, columns, '#')
      R_wf = columns(:,1)
      call convert_length(R_wf, cfg%runits_in, "au")
    else
      call resolve_length(cfg%rmin, cfg%box_rmin, cfg%runits_in)
      call resolve_length(cfg%rmax, cfg%box_rmax, cfg%runits_in)
      if(cfg%rmin .ge. cfg%rmax) then
        write(stderr, '("RMIN: ", F10.4)') cfg%rmin
        write(stderr, '("RMAX: ", F10.4)') cfg%rmax
        call die("RMIN must be smaller than RMAX")
      endif
      allocate(R_wf(cfg%nR_wf))
      R_wf(1) = cfg%rmin
      if(cfg%nR_wf .gt. 1) R_wf(cfg%nR_wf) = cfg%rmax
      if(cfg%nR_wf .gt. 2) R_wf(2:cfg%nR_wf-1) = &
        [( cfg%rmin + real(i-1, kind=dp) * (cfg%rmax - cfg%rmin)/real(cfg%nR_wf - 1, kind=dp), i=2, cfg%nR_wf-1 )]
    endif

    if(minval(R_wf) .lt. cfg%box_rmin .OR. maxval(R_wf) .gt. cfg%box_rmax) then
      write(stderr, '("evaluation grid (bohr): ", 2ES30.20)') minval(R_wf), maxval(R_wf)
      write(stderr, '("box             (bohr): ", 2ES30.20)') cfg%box_rmin, cfg%box_rmax
      call die("The wavefunction evaluation grid cannot lie outside the box")
    endif

  end subroutine build_eval_grid

  ! -----------------------------------------------------------------------------------------------!
  subroutine read_namelist(funit, cfg)
    !! Reads the CONTROL namelist (from FUNIT, e.g. stdin) that controls program execution. All physical-unit
    !! selectors must be specified explicitly; there are no implicit unit defaults. THETA is read in degrees
    !! and converted to radians here. RMIN/RMAX are optional and left at a negative sentinel when omitted, to
    !! be resolved against the input grid by MAIN. They are in the same units as the input R grid

    use seecs__constants,  only: pi
    use seecs__characters, only: to_lower

    implicit none (type, external)

    integer,           intent(in)  :: funit !! File unit from which to read the namelist
    type(config_type), intent(out) :: cfg   !! Global configuration type to return

    integer,  parameter :: DEFAULT_INT  = -1
    integer,  parameter :: CHARLEN = 1000 ! -- default character length
    integer,  parameter :: ULEN = 10     ! -- special unit-selector buffer length

    logical :: flag
    integer :: io

    ! -- namelist variables (with defaults; unit selectors deliberately have NO default)
    integer  :: k       = DEFAULT_INT
    integer  :: nelem   = DEFAULT_INT
    integer  :: ndropl  = DEFAULT_INT
    integer  :: ndropr  = DEFAULT_INT
    integer  :: jrot    = DEFAULT_INT
    integer  :: nwf     = DEFAULT_INT
    integer  :: nR_wf   = DEFAULT_INT
    logical  :: do_ecs  = .false.
    real(dp) :: redmass = UNSET
    real(dp) :: theta   =UNSET
    real(dp) :: R0      =UNSET
    real(dp) :: rmin    = UNSET   !! optional; default (<0) is to use grid lower endpoint
    real(dp) :: rmax    = UNSET   !! optional; default (<0) is to use grid upper endpoint
    real(dp) :: box_rmin    = UNSET   !! optional; lower edge of the B-spline box
    real(dp) :: box_rmax    = UNSET   !! optional; upper edge of the B-spline box
    real(dp) :: bl = UNSET !! optional, ψ'/ψ = +BL. needs NDROPL=0
    real(dp) :: br = UNSET !! optional, ψ'/ψ = -BR. Needs NDROPR=0

    character(CHARLEN) :: potential_input_file = ""   !! Two-column input file: R V(R)
    character(CHARLEN) :: energies_output_file = ""   !! ψ energies
    character(CHARLEN) :: wfs_output_file      = ""   !! ψ(R) on the evaluation grid
    character(CHARLEN) :: rgrid_input_file     = ""   !! optional; evaluation grid, one R-value per line. Supercedes NR_WF/RMIN/RMA""
    character(CHARLEN) :: dwfs_output_file     = ""   !! optional; ψ'(R) on the evaluation grid
    character(CHARLEN) :: edges_output_file    = ""   !! optional; ψ and ψ' at the box edges
    character(CHARLEN) :: basis_output_file    = ""   !! optional; knots and B-spline coefficients

    character(ULEN) :: runits_in  = ""    ! -- distance units of the potential file R column (and R0/RMIN/RMAX/BOX_*)
    character(ULEN) :: eunits_in  = ""    ! -- energy units of the potential file V column
    character(ULEN) :: munits_in  = ""    ! -- units of REDMASS
    character(ULEN) :: runits_out = ""    ! -- distance units for the R_WF grid in the wavefunction file
    character(ULEN) :: eunits_out = ""    ! -- energy units for the energies file
    character(ULEN) :: bunits_out = ""    ! -- units for the rotational constants

    namelist / control /                                            &
        k, nelem, ndropl, ndropr, jrot, nwf, nR_wf, redmass         &
      , do_ecs, R0, theta                                           &
      , rmin, rmax, box_rmin, box_rmax, bl, br                      &
      , potential_input_file, energies_output_file, wfs_output_file &
      , rgrid_input_file, dwfs_output_file, edges_output_file       &
      , basis_output_file                                           &
      , runits_in,  eunits_in,  munits_in                           &
      , runits_out, eunits_out, bunits_out

    read(funit, nml=control, iostat=io)
    if(io .ne. 0) call die("Error reading the CONTROL namelist")

    ! -- required variables
    flag = .false.

    call check(k       .ne. DEFAULT_INT, "Please define the B-spline order K",            flag)
    call check(nelem   .ne. DEFAULT_INT, "Please define the number of elements NELEM",    flag)
    call check(ndropl  .ne. DEFAULT_INT, "Please define the left BC drop NDROPL",         flag)
    call check(ndropr  .ne. DEFAULT_INT, "Please define the right BC drop NDROPR",        flag)
    call check(jrot    .ne. DEFAULT_INT, "Please define the rotational number JROT",      flag)
    call check(nwf     .ne. DEFAULT_INT, "Please define the number of wavefunctions NWF", flag)
    call check(redmass .ne. UNSET,       "Please define the reduced mass REDMASS",         flag)
    call check(nR_wf .ne. DEFAULT_INT .OR. len_trim(rgrid_input_file) .gt. 0 &
      , "Please define the number of eval points NR_WF or give RGRID_INPUT_FILE", flag)

    ! -- ECS only
    call check(.not. do_ecs .OR. theta .ne. UNSET, "Please define the scaling angle THETA (deg) for ECS", flag)
    call check(.not. do_ecs .OR. R0    .ne. UNSET, "Please define the scaling radius R0 for ECS",        flag)

    ! -- files
    call check(len_trim(potential_input_file) .gt. 0, "Please define POTENTIAL_INPUT_FILE", flag)
    call check(len_trim(energies_output_file) .gt. 0, "Please define ENERGIES_OUTPUT_FILE", flag)
    call check(len_trim(wfs_output_file)      .gt. 0, "Please define WFS_OUTPUT_FILE",      flag)

    ! -- units
    call check(len_trim(runits_in)  .gt. 0, "Please define input distance units RUNITS_IN",   flag)
    call check(len_trim(eunits_in)  .gt. 0, "Please define input energy units EUNITS_IN",     flag)
    call check(len_trim(munits_in)  .gt. 0, "Please define input mass units MUNITS_IN",       flag)
    call check(len_trim(runits_out) .gt. 0, "Please define output distance units RUNITS_OUT", flag)
    call check(len_trim(eunits_out) .gt. 0, "Please define output energy units EUNITS_OUT",   flag)
    call check(len_trim(bunits_out) .gt. 0, "Please define output B units BUNITS_OUT",        flag)

    if(flag) then
      write(stderr, *)
      call die("Critically undefined namelist variables detected. See above messages")
    endif

    ! -- value checks
    flag = .false.

    call check(k .ge. 2,      "B-spline order k must be at least 2",               flag)
    call check(nelem .ge. 1,  "Number of elements NELEM must be at least 1",       flag)
    call check(ndropl .ge. 0, "Left BC NDROPL must be at least 0",                 flag)
    call check(ndropr .ge. 0, "Right BC NDROPR must be at least 0",                flag)
    call check(jrot .ge. 0,   "Rotational quantum number JROT must be at least 0", flag)
    call check(nwf .ge. 1,    "Number of wavefunctions NWF must be at least 1",    flag)
    call check(redmass .gt. 0.0_dp, "Reduced mass REDMASS must be greater than 0.0",       flag)
    call check(nR_wf .ge. 1 .OR. len_trim(rgrid_input_file) .gt. 0, "Number of evaluation points NR_WF must be at least 1",                    flag)
    call check(len_trim(rgrid_input_file) .eq. 0 .OR. (rmin .eq. UNSET .AND. rmax .eq. UNSET .AND. nR_wf .eq. DEFAULT_INT) &
              , "RGRID_INPUT_FILE replaces NR_WF, RMIN and RMAX; give one or the other",   flag)
    call check(bl .eq. UNSET .OR. ndropl .eq. 0, "BL needs the edge B-spline! use NDROPL = 0", flag)
    call check(br .eq. UNSET .OR. ndropr .eq. 0, "BR needs the edge B-spline! use NDROPR = 0", flag)
    if(rmin .ne. UNSET .AND. rmax .ne. UNSET) call check(rmin .lt. rmax, "RMIN must be less than RMAX", flag)
    if(box_rmin .ne. UNSET .AND. box_rmax .ne. UNSET) call check(box_rmin .lt. box_rmax, "BOX_RMIN must be < BOX_RMAX", flag)

    ! -- θ  and nelem check for ECS
    if(do_ecs) then
      call check(theta .ge. 0.0_dp .AND. theta .lt. 90.0_dp, "Scaling angle theta must be in [0,90] degrees", flag)
      call check(nelem .ge. 2, "ECS needs NELEM ≥ 2 for R0 to sit on an interior knot", flag)
    endif

    if(flag) then
      write(stderr, *)
      call die("Problematic namelist values detected. See above.")
    endif

    call to_lower(runits_in)  ; call to_lower(eunits_in)  ; call to_lower(munits_in)
    call to_lower(runits_out) ; call to_lower(eunits_out) ; call to_lower(bunits_out)

    call check_runit(runits_in,  "RUNITS_IN") ; call check_runit(runits_out, "RUNITS_OUT")
    call check_eunit(eunits_in,  "EUNITS_IN") ; call check_eunit(eunits_out, "EUNITS_OUT")
    call check_munit(munits_in,  "MUNITS_IN") ; call check_bunit(bunits_out, "BUNITS_OUT")

    ! -- θ: ° -> rads
    if(do_ecs) theta = theta * pi / 180._dp

    ! -- populate the config
    cfg % k        = k
    cfg % nelem    = nelem
    cfg % ndropl   = ndropl
    cfg % ndropr   = ndropr
    cfg % jrot     = jrot
    cfg % nwf      = nwf
    cfg % nR_wf    = nR_wf
    cfg % do_ecs   = do_ecs
    cfg % redmass  = redmass
    cfg % theta    = theta
    cfg % R0       = R0
    cfg % rmin     = rmin
    cfg % rmax     = rmax
    cfg % box_rmin = box_rmin
    cfg % box_rmax = box_rmax
    if(bl .ne. UNSET) cfg % bl = bl
    if(br .ne. UNSET) cfg % br = br

    cfg % potential_input_file = trim(potential_input_file)
    cfg % energies_output_file = trim(energies_output_file)
    cfg % wfs_output_file      = trim(wfs_output_file)
    cfg % rgrid_input_file     = trim(rgrid_input_file)
    cfg % dwfs_output_file     = trim(dwfs_output_file)
    cfg % edges_output_file    = trim(edges_output_file)
    cfg % basis_output_file    = trim(basis_output_file)

    cfg % runits_in  = trim(runits_in)
    cfg % eunits_in  = trim(eunits_in)
    cfg % munits_in  = trim(munits_in)
    cfg % runits_out = trim(runits_out)
    cfg % eunits_out = trim(eunits_out)
    cfg % bunits_out = trim(bunits_out)

  end subroutine read_namelist

  ! ---------------------------------------------------------------------------------------------------------------------------- !
  subroutine check_runit(u, name)
    character(*), intent(in) :: u, name
    select case(trim(u))
    case("au", "bohr", "angstrom")
      ! ok
    case default
      call die(name//" must be 'au', 'bohr', or 'angstrom' (got '"//trim(u)//"')")
    end select
  end subroutine check_runit

  ! ---------------------------------------------------------------------------------------------------------------------------- !
  subroutine check_eunit(u, name)
    character(*), intent(in) :: u, name
    select case(trim(u))
    case("hartree", "au", "ev", "invcm", "rydberg")
      ! ok
    case default
      call die(name//" must be 'hartree', 'au', 'ev', 'invcm', or 'rydberg' (got '"//trim(u)//"')")
    end select
  end subroutine check_eunit

  ! ---------------------------------------------------------------------------------------------------------------------------- !
  subroutine check_munit(u, name)
    character(*), intent(in) :: u, name
    select case(trim(u))
    case("amu", "au")
      ! ok
    case default
      call die(name//" must be 'amu', or 'au' (got '"//trim(u)//"')")
    end select
  end subroutine check_munit

  ! ---------------------------------------------------------------------------------------------------------------------------- !
  subroutine check_bunit(u, name)
    character(*), intent(in) :: u, name
    select case(trim(u))
    case("invcm", "mhz", "hartree", "au")
      ! ok
    case default
      call die(name//" must be 'invcm', 'mhz', 'au', or 'hartree' (got '"//trim(u)//"')")
    end select
  end subroutine check_bunit

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine read_potential(filename, rvals, vvals)
    !! Read the potential at FILENAME

    implicit none (type, external)

    character(*), intent(in) :: filename
      !! The potential lives here as R V columns (space-separated)
    real(dp), intent(out), allocatable :: rvals(:)
      !! R-grid
    real(dp), intent(out), allocatable :: vvals(:)
      !! V(R)

    integer :: n
    real(dp), allocatable :: columns(:,:)

    call read_columns(filename, 2, columns, '#')
    rvals = columns(:, 1)
    vvals = columns(:, 2)

    ! -- R-grid must be monotonically increasing
    n = size(rvals, 1)
    if(n .lt. 2) call die("The potential file " // filename // " should have at least two lines of data.")
    if(any(rvals(2:n) .le. rvals(1:n-1))) call die("The R-grid in the potential file " // filename // &
      " must be monotonically increasing")

  end subroutine read_potential

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine read_columns(fname, ncol, columns, comment_char)
    !! Read the first NCOL numeric entries from a file that may contain comments, determined by COMMENT_CHAR

    use iso_fortran_env,   only: iostat_end
    use seecs__characters, only: i2c => int2char

    implicit none (type, external)

    character(*), intent(in) :: fname
    integer,      intent(in) :: ncol
    real(dp),     intent(out), allocatable :: columns(:,:)
    character(1), intent(in), optional :: comment_char

    real(dp) :: row(ncol)

    character(1) :: comment_char_

    logical :: skip
    integer :: count
    integer :: inunit
    integer :: io
    integer :: iloop
    integer :: linenumber

    character(1000) :: line

    ! -- default comment character
    comment_char_ = "!" ; if(present(comment_char)) comment_char_ = comment_char

    associate(comment_char => comment_char_)

    open(newunit = inunit, file = fname, action="read", status="old", iostat=io)
    if(io .ne. 0) then
      write(stderr, '("IOSTAT = ", I0)') io
      call die("Problem opening file " // fname)
    endif

    ! -- first pass counts rows, second pass reads rows
    filereads: do iloop=1, 2

      count      = 0
      linenumber = 0

      do
        read(inunit, "(A)", iostat = io) line
        if(io .eq. iostat_end) exit
        if(io .ne. 0) then
          write(stderr, '("IOSTAT = ", I0)') io
          call die("Problem reading data from file " // fname)
        endif
        linenumber = linenumber + 1
        ! -- drop comment if any, cycle if nothing leftover
        call strip_comment(line, comment_char, skip)
        if(skip) cycle
        read(line, *, iostat = io) row
        if(io .ne. 0) call die("Could not read " // i2c(ncol) // " number(s) from line " // i2c(linenumber) // " of " // fname)
        count = count + 1
        if(iloop .eq. 1) cycle
        columns(count, :) = row
      enddo

      if(iloop .eq. 2) exit filereads

      if(count .eq. 0) call die("No data found in file " // fname)
      allocate(columns(count, ncol))
      rewind(inunit)

    enddo filereads

    end associate

    close(inunit)


  end subroutine read_columns

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine strip_comment(line, comment_char, skip)
    !! Whitespace everything in line from the first comment character onwards.
    !! Skip returns .true. if the line is all whitespace afterwards
    implicit none(type, external)
    character(*), intent(inout) :: line
    character(1), intent(in)    :: comment_char
    logical,      intent(out)   :: skip

    integer :: comment_start

    comment_start = scan(line, comment_char)
    if(comment_start .gt. 0) line(comment_start:) = ""
    skip = len_trim(line) .eq. 0

  end subroutine strip_comment

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine open_output(filename, who, funit)
    !! Opens an output file for writing
    implicit none (type, external)
    character(*), intent(in) :: filename, who
    integer,      intent(out) :: funit
    integer :: io
    open(newunit=funit, file=filename, action="write", status="replace", iostat=io)
    if(io .eq. 0) return
    write(stderr, '("IOSTAT: ", I0)') io
    call die("Trouble opening " // who // " output file at "//filename//". Please ensure its parent directory exists.")
  end subroutine open_output

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine write_energies(filename, energies, brv, jrot, eunits, bunits, is_cmplx)
    implicit none (type, external)
    character(*), intent(in) :: filename
    complex(dp),  intent(in) :: energies(:), brv(:)
    integer,      intent(in) :: jrot
    character(*), intent(in) :: eunits, bunits
    logical,      intent(in) :: is_cmplx
    integer :: funit, iv
    call open_output(filename, "energies", funit)
    write(funit, '(A)')     "# (ro)vibrational energies (" // trim(merge("ECS   ", "no ECS", is_cmplx)) // ")"
    write(funit, '(A)')     "# energy units: "//trim(eunits)//"  |  B units: "//trim(bunits)
    write(funit, '(A, I0)') "# rotational quantum number: j = ", jrot
    if(is_cmplx) then
      write(funit, '("# ", A6, 4(1X, A26) )') "v", "Re(E)", "Im(E)", "Re(B)", "Im(B)"
      do iv = 1, size(energies, 1)
        write(funit, '(2X, I6, 4(1X, ES26.16E3) )') iv - 1, energies(iv), brv(iv)
      enddo
    else
      write(funit, '("# ", A6, 2(1X, A26) )') "v", "E", "B"
      do iv = 1, size(energies, 1)
        write(funit, '(2X, I6, 2(1X, ES26.16E3) )') iv - 1, energies(iv)%re, brv(iv)%re
      enddo
    endif
    close(funit)
  end subroutine write_energies

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine write_wfs(filename, R_wf, wfs, runits, is_cmplx, who)
    !! Writes wavefunctions (WHO="ψ") or their derivatives (WHO="ψ'") on the grid R_WF.
    !! One state per column of the output file
    implicit none (type, external)
    character(*), intent(in) :: filename
    real(dp),     intent(in) :: R_wf(:)
    complex(dp),  intent(in) :: wfs(:,:)
    character(*), intent(in) :: runits
    logical,      intent(in) :: is_cmplx
    character(*), intent(in) :: who
    integer :: funit, iR
    call open_output(filename, "wavefunction", funit)
    write(funit, '(A)') "# wavefunctions (" // trim(merge("ECS   ", "no ECS", is_cmplx)) // ")"
    write(funit, '(A)') "# distance units: "//trim(runits)//"  |  "//who//"(R) in au"
    if(is_cmplx) then
      write(funit, '("# ", 5A25, " ...")') "R", "Re["//who//"₀(R)]", "Im["//who//"₀(R)]" &
                                              , "Re["//who//"₁(R)]", "Im["//who//"₁(R)]"
      do iR = 1, size(R_wf, 1)
        write(funit, '(2X, *(ES25.16E3, 1X))') R_wf(iR), wfs(iR, :)
      enddo
    else
      write(funit, '("# ", 3A25, " ...")') "R", who//"₀(R)", who//"₁(R)"
      do iR = 1, size(R_wf, 1)
        write(funit, '(2X, *(ES25.16E3, 1X))') R_wf(iR), wfs(iR, :)%re
      enddo
    endif
    close(funit)
  end subroutine write_wfs

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine write_edges(filename, basis, wfl, dwfl, wfr, dwfr, is_cmplx)
    !! Write ψ and ψ' for each state at both box edges (atomic units)
    implicit none (type, external)
    character(*),     intent(in) :: filename
    type(basis_type), intent(in) :: basis
    complex(dp),      intent(in) :: wfl(:), dwfl(:), wfr(:), dwfr(:)
    logical,          intent(in) :: is_cmplx
    integer :: funit, iv
    call open_output(filename, "edge values", funit)
    write(funit, '(A)') "# wavefunction values and slopes at the box edges (atomic units)"
    write(funit, '(A, 2ES26.16E3)') "# Rmin, Rmax (bohr): ", basis%tx(1), basis%tx(size(basis%tx, 1))
    if(is_cmplx) then
      write(funit, '(A)') "# derivatives at Rmax are along the ECS contour, dψ/dz"
      write(funit, '("# ", A6, 8(1X, A25) )') "v", "Re ψ(Rmin)", "Im ψ(Rmin)", "Re ψ'(Rmin)", "Im ψ'(Rmin)" &
                                                 , "Re ψ(Rmax)", "Im ψ(Rmax)", "Re ψ'(Rmax)", "Im ψ'(Rmax)"
      do iv = 1, size(wfl, 1)
        write(funit, '(2X, I6, 8(1X, ES25.16E3) )') iv - 1, wfl(iv), dwfl(iv), wfr(iv), dwfr(iv)
      enddo
    else
      write(funit, '("# ", A6, 4(1X, A25) )') "v", "ψ(Rmin)", "ψ'(Rmin)", "ψ(Rmax)", "ψ'(Rmax)"
      do iv = 1, size(wfl, 1)
        write(funit, '(2X, I6, 4(1X, ES25.16E3) )') iv - 1, wfl(iv)%re, dwfl(iv)%re, wfr(iv)%re, dwfr(iv)%re
      enddo
    endif
    close(funit)
  end subroutine write_edges

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine write_basis(filename, basis, coeffs, is_cmplx)
    !! Write everything that we could need to rebuild the wavefunctions somewhere else:
    !! - basis parameters
    !! - knot vectors
    !! - B-spline coefficients
    !! (atomic units)
    implicit none (type, external)
    character(*),     intent(in) :: filename
    type(basis_type), intent(in) :: basis
    complex(dp),      intent(in) :: coeffs(:,:)
    logical,          intent(in) :: is_cmplx
    integer :: funit, i
    call open_output(filename, "basis", funit)
    write(funit, '(A)') "# B-spline basis and coefficients (atomic units)"
    write(funit, '(A)') "# ψ_v(R) = Σ_i c(i,v) B_{i+ndropl}(R), B_j being the clamped B-splines of order k on the knots below"
    write(funit, '(A)') "# k nelem nbasis nactive ndropl ndropr nstates"
    write(funit, '(7(1X, I0))') basis%kx, basis%nelem, basis%nbasis, basis%nactive, basis%ndropl, basis%ndropr, size(coeffs, 2)
    write(funit, '(A)') "# ECS (T/F), scaling radius R0 (bohr), scaling angle (radians)"
    write(funit, '(1X, L1, 2(1X, ES25.16E3))') basis%do_ecs, basis%R0, basis%theta
    write(funit, '(A, I0, A)') "# knots (", size(basis%tx, 1), ")"
    write(funit, '(ES26.16E3)') basis%tx
    if(is_cmplx) then
      write(funit, '(A)') "# coefficients: row = active B-spline, columns = Re, Im of each state"
      do i = 1, size(coeffs, 1)
        write(funit, '(*(ES26.16E3, 1X))') coeffs(i, :)
      enddo
    else
      write(funit, '(A)') "# coefficients: row = active B-spline, column = state"
      do i = 1, size(coeffs, 1)
        write(funit, '(*(ES26.16E3, 1X))') coeffs(i, :)%re
      enddo
    endif
    close(funit)
  end subroutine write_basis

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  subroutine check(comparison, message, flag)
    !! If COMPARISON is FALSE, print MESSSAGE and make flag TRUE
    implicit none(type, external)
    logical,      intent(in)    :: comparison
    character(*), intent(in)    :: message
    logical,      intent(inout) :: flag
    if(comparison) return
    write(stderr, '("ERROR: ", A)') message
    if(flag) return
    flag = .true.
  end subroutine check

! ================================================================================================================================ !
end program seecs_program
! ================================================================================================================================ !
