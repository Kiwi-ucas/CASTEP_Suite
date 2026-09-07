!  headless_cli.f90 — non-interactive subcommands for CASTEP_Suite.
!
!  Usage:
!    CASTEP_Suite <subcommand> [args]
!
!  When the binary is started with NO arguments the interactive menu runs
!  (main.f90 falls through to the menu loop when run_headless_cli returns
!  RC_FALLTHROUGH). With a recognized first argument the matching subcommand
!  runs and the program exits.
!
!  Subcommands:
!    precastep <input> [--task N] [--xc S] [--cutoff eV] [--vdw S] [--pseudo S]
!                [--kpoint S] [--kgrid a,b,c] [--scf eV] [--sym S] [--spin]
!                [--spectral bandstructure|pdos] [--prod F] [--interm F]
!                [--out BASE]
!    bands <in.bands> [--csv OUT.csv] [--smear eV]
!    dos <in.bands> [--smear eV] [--csv OUT.csv]
!    pdos <PREFIX> [--smear eV] [--csv OUT.csv]
!    phonon_dos <in.phonon> [--smear cm-1] [--csv OUT.csv]
!    ir <in.castep> [--smear cm-1] [--csv OUT.csv]
!    raman <in.castep> [--smear cm-1] [--csv OUT.csv]
!    thermo <in.phonon> [--tmin K] [--tmax K] [--npts N] [--csv OUT.csv]
!    polarizability <in.castep> <cp2k_dir> [--temp K] [--dt fs]
!    frozen_phonon <in.phonon> [--mode N] [--xc S] [--cutoff eV] [--out DIR]
!    convert <in> --to cif|pdb|cell [--out FILE]
!    structure_json <in> [--out FILE.json]
!    structure_export <in.json> --to cif|pdb|cell [--out FILE]
!    help
!
module headless_cli
    use castep_config, only: &
        dp, castep_config_t, cif_data_t, atom_t, bands_data_t, pdos_data_t, &
        default_config, HARTREE_TO_EV, &
        compute_cartesian_lattice, &
        TASK_ENERGY, TASK_GEOMETRY_OPT, TASK_ELECTRONIC_SPECTRO, &
        TASK_TRANSITION_STATE, TASK_PHONON, TASK_PHONON_EFIELD, &
        TASK_EFIELD, TASK_THERMODYNAMICS, &
        PHONON_METHOD_DFPT, PHONON_METHOD_FD, PHONON_FINE_SUPERCELL, &
        PSEUDO_NCP19, IO_PARSE_ERROR
    use parser, only: parse_cif_inline, parse_pdb_inline, parse_cell_inline, &
        clean_element_symbol
    use symmetry, only: expand_cif_symmetry
    use cell_writer, only: write_cell_file
    use param_writer, only: write_param_file
    use bands_parser, only: parse_bands_file, free_bands_data
    use dos_compute, only: compute_total_dos, compute_pdos, N_CHANNELS
    use dos_plotter, only: write_dos_csv, write_pdos_csv
    use pdos_parser, only: parse_pdos_file, free_pdos_data
    use phonon_dos, only: phonon_dos_data_t, parse_phonon_file, &
        compute_phonon_dos, free_phonon_dos_data
    use castep_vib, only: vib_data_t, parse_castep_vib, compute_ir_spectrum, &
        compute_raman_spectrum, free_vib_data
    use phonon_modes, only: phonon_modes_data_t, parse_phonon_eigenvectors, &
        free_phonon_modes_data
    use thermodynamics, only: thermo_data_t, compute_thermodynamics, &
        free_thermo_data
    use polarizability, only: pol_data_t, parse_castep_file, &
        parse_cp2k_dipoles, unwrap_dipoles, compute_static_dielectric_windowed, &
        compute_polarizability, free_pol_data
    use crystal_json, only: write_crystal_json_cif, read_crystal_json_to_cif
    use poscastep_menu, only: write_cif_file, write_cell_simple, write_pdb_file, &
        invert_lattice_3x3, frozen_phonon_populate_cfg, &
        frozen_phonon_write_inputs, frozen_phonon_int_str
    implicit none
    private

    public :: run_headless_cli

    integer, parameter :: MAX_ARGS  = 128
    integer, parameter :: RC_HANDLED     = 0
    integer, parameter :: RC_FALLTHROUGH = 100
    integer, parameter :: RC_USAGE       = 101

contains

    ! ====================================================================
    !  Entry point
    ! ====================================================================
    subroutine run_headless_cli(rc)
        integer, intent(out) :: rc
        character(len=512), allocatable :: args(:)
        character(len=512) :: cmd
        integer :: nargs, i

        nargs = command_argument_count()
        if (nargs == 0) then
            rc = RC_FALLTHROUGH
            return
        end if
        if (nargs > MAX_ARGS) then
            write(*, '(a,i0,a)') 'headless_cli: too many arguments (max ', &
                MAX_ARGS, ').'
            rc = RC_USAGE
            return
        end if

        allocate(args(nargs))
        do i = 1, nargs
            call get_command_argument(i, args(i))
        end do
        cmd = trim(args(1))

        select case (trim(cmd))
        case ('precastep');          call cmd_precastep(args, nargs, rc)
        case ('bands');            call cmd_bands(args, nargs, rc)
        case ('dos');              call cmd_dos(args, nargs, rc)
        case ('pdos');             call cmd_pdos(args, nargs, rc)
        case ('phonon_dos');       call cmd_phonon_dos(args, nargs, rc)
        case ('ir');               call cmd_ir(args, nargs, rc)
        case ('raman');            call cmd_raman(args, nargs, rc)
        case ('thermo');           call cmd_thermo(args, nargs, rc)
        case ('polarizability');   call cmd_polarizability(args, nargs, rc)
        case ('frozen_phonon');    call cmd_frozen_phonon(args, nargs, rc)
        case ('convert');          call cmd_convert(args, nargs, rc)
        case ('structure_json');   call cmd_structure_json(args, nargs, rc)
        case ('structure_export'); call cmd_structure_export(args, nargs, rc)
        case ('help', '')
            call print_usage()
            rc = RC_HANDLED
        case default
            write(*, '(a)') 'headless_cli: unknown subcommand: ' // trim(cmd)
            call print_usage()
            rc = RC_USAGE
        end select
    end subroutine run_headless_cli


    ! ====================================================================
    !  Argument helpers
    ! ====================================================================
    !! Locate "--key <val>" or "--key=<val>" among args(2:).
    function get_flag(args, nargs, key, val) result(found)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        character(len=*), intent(in) :: key
        character(len=512), intent(out) :: val
        logical :: found
        integer :: i, lk
        val = ''
        found = .false.
        lk = len_trim(key)
        do i = 2, nargs
            if (len_trim(args(i)) >= 2 + lk .and. args(i)(1:2) == '--' .and. &
                args(i)(3:2+lk) == trim(key)) then
                if (args(i)(3+lk:3+lk) == '=') then
                    val = args(i)(4+lk:)
                    found = .true.
                else if (i < nargs) then
                    val = trim(args(i+1))
                    found = .true.
                end if
                return
            end if
        end do
    end function get_flag

    !! True if the bare flag "--key" is present.
    pure function has_flag(args, nargs, key) result(found)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        character(len=*), intent(in) :: key
        logical :: found
        integer :: i
        found = .false.
        do i = 2, nargs
            if (trim(args(i)) == '--' // trim(key)) then
                found = .true.
                return
            end if
        end do
    end function has_flag

    !! The Nth positional (non-flag) argument among args(2:).
    function positional(args, nargs, which, tok) result(found)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs, which
        character(len=512), intent(out) :: tok
        logical :: found
        integer :: i, cnt
        character(len=512) :: t
        tok = ''
        found = .false.
        cnt = 0
        i = 2
        do while (i <= nargs)
            t = trim(args(i))
            if (len(t) > 2 .and. t(1:2) == '--') then
                ! Flag token: "--key=value" is self-contained; "--key value"
                ! consumes the next token too; the bare flag "--spin" consumes
                ! only itself.
                if (index(t, '=') == 0 .and. t /= '--spin' .and. i < nargs) then
                    i = i + 2
                else
                    i = i + 1
                end if
                cycle
            end if
            cnt = cnt + 1
            if (cnt == which) then
                tok = t
                found = .true.
                return
            end if
            i = i + 1
        end do
    end function positional

    ! "a/b/name.ext" -> "name"  (basename without extension).
    pure function stem_of(path) result(stem)
        character(len=*), intent(in)  :: path
        character(len=512) :: stem
        integer :: n
        stem = trim(path)
        n = len_trim(stem)
        do while (n > 0)
            if (stem(n:n) == '/' .or. stem(n:n) == '\') then
                stem = stem(n+1:)
                n = len_trim(stem)
                cycle
            end if
            n = n - 1
        end do
        do n = len_trim(stem), 1, -1
            if (stem(n:n) == '.') then
                stem = stem(1:n-1)
                exit
            end if
        end do
        stem = trim(stem)
    end function stem_of

    pure function upper(s) result(res)
        character(len=*), intent(in)  :: s
        character(len=512) :: res
        integer :: i, c
        res = ''
        do i = 1, len_trim(s)
            c = iachar(s(i:i))
            if (c >= iachar('a') .and. c <= iachar('z')) then
                res(i:i) = char(c - 32)
            else
                res(i:i) = s(i:i)
            end if
        end do
    end function upper

    pure function lower(s) result(res)
        character(len=*), intent(in)  :: s
        character(len=512) :: res
        integer :: i, c
        res = ''
        do i = 1, len_trim(s)
            c = iachar(s(i:i))
            if (c >= iachar('A') .and. c <= iachar('Z')) then
                res(i:i) = char(c + 32)
            else
                res(i:i) = s(i:i)
            end if
        end do
    end function lower

    ! Map a user task selector (number 1-8 or alias) to the internal task.
    subroutine map_task(sel, task, ok)
        character(len=*), intent(in)  :: sel
        character(len=*), intent(out) :: task
        logical, intent(out) :: ok
        character(len=32) :: u
        integer :: num, ios
        ok = .false.
        task = ''
        u = trim(upper(sel))
        read(u, *, iostat=ios) num
        if (ios == 0) then
            select case (num)
            case (1); task = TASK_ENERGY; ok = .true.
            case (2); task = TASK_GEOMETRY_OPT; ok = .true.
            case (3); task = TASK_ELECTRONIC_SPECTRO; ok = .true.
            case (4); task = TASK_PHONON; ok = .true.
            case (5); task = TASK_PHONON_EFIELD; ok = .true.
            case (6); task = TASK_EFIELD; ok = .true.
            case (7); task = TASK_THERMODYNAMICS; ok = .true.
            case (8); task = TASK_TRANSITION_STATE; ok = .true.
            end select
            return
        end if
        select case (u)
        case ('ENERGY', 'SINGLEPOINT');    task = TASK_ENERGY; ok = .true.
        case ('GEOMOPT', 'GEOM_OPT', 'GEOMETRYOPTIMISATION'); task = TASK_GEOMETRY_OPT; ok = .true.
        case ('SPECTROSCOPY', 'SPECTRO', 'BANDS'); task = TASK_ELECTRONIC_SPECTRO; ok = .true.
        case ('PHONON');                   task = TASK_PHONON; ok = .true.
        case ('PHONON_EFIELD', 'PHONON+EFIELD'); task = TASK_PHONON_EFIELD; ok = .true.
        case ('EFIELD', 'ELECTRIC_FIELD'); task = TASK_EFIELD; ok = .true.
        case ('THERMO', 'THERMODYNAMICS'); task = TASK_THERMODYNAMICS; ok = .true.
        case ('CINEB', 'NEB');            task = TASK_TRANSITION_STATE; ok = .true.
        end select
    end subroutine map_task

    ! Short label for auto output naming (mirrors cli_menu task_short_label).
    pure function task_short(task) result(lbl)
        character(len=*), intent(in)  :: task
        character(len=32) :: lbl
        select case (trim(task))
        case (TASK_ENERGY);             lbl = 'Energy'
        case (TASK_GEOMETRY_OPT);       lbl = 'GeomOpt'
        case (TASK_ELECTRONIC_SPECTRO); lbl = 'ElecSpectro'
        case (TASK_PHONON);             lbl = 'Phonon'
        case (TASK_PHONON_EFIELD);      lbl = 'PhononEfield'
        case (TASK_EFIELD);             lbl = 'Efield'
        case (TASK_THERMODYNAMICS);     lbl = 'Thermo'
        case (TASK_TRANSITION_STATE);   lbl = 'CINEB'
        case default
            lbl = trim(task)
        end select
    end function task_short

    ! Append extension if missing.
    pure subroutine ensure_ext(filename, ext)
        character(len=*), intent(inout) :: filename
        character(len=*), intent(in)    :: ext
        integer :: nf, ne
        nf = len_trim(filename)
        ne = len_trim(ext)
        if (nf < ne .or. filename(nf-ne+1:nf) /= ext) then
            filename = trim(filename) // ext
        end if
    end subroutine ensure_ext

    ! Parse "a,b,c" into three integers.
    subroutine parse_ivec3(s, v, ok)
        character(len=*), intent(in)  :: s
        integer, intent(out) :: v(3)
        logical, intent(out) :: ok
        character(len=64) :: buf
        integer :: ios
        ok = .false.
        v = [1, 1, 1]
        buf = trim(s)
        read(buf, *, iostat=ios) v(1), v(2), v(3)
        ok = (ios == 0)
    end subroutine parse_ivec3

    ! Best-effort real parse: on success overwrite val, on failure leave it.
    ! Uses list-directed input so "500" and "1e-4" both parse correctly.
    subroutine try_parse_real(s, val)
        character(len=*), intent(in)    :: s
        real(dp), intent(inout) :: val
        real(dp) :: tmp
        character(len=256) :: buf
        integer :: ios
        buf = trim(s)
        read(buf, *, iostat=ios) tmp
        if (ios == 0) val = tmp
    end subroutine try_parse_real

    ! Strict parse of a user-supplied numeric flag value.
    function parse_real_flag(s, val) result(ok)
        character(len=*), intent(in) :: s
        real(dp), intent(out) :: val
        logical :: ok
        character(len=256) :: buf
        integer :: ios
        ok = .false.
        val = 0.0_dp
        buf = trim(s)
        read(buf, *, iostat=ios) val
        ok = (ios == 0)
    end function parse_real_flag

    ! Convert cif atom coordinates from fractional to Cartesian in place.
    ! No-op when coordinates are already Cartesian.
    subroutine frac_to_cartesian(cif)
        type(cif_data_t), intent(inout) :: cif
        real(dp) :: lat(3, 3)
        real(dp) :: fx, fy, fz
        integer :: i
        if (.not. cif%positions_fractional) return
        lat = compute_cartesian_lattice(cif%a, cif%b, cif%c, &
            cif%alpha, cif%beta, cif%gamma)
        do i = 1, cif%n_atoms
            fx = cif%atoms(i)%x
            fy = cif%atoms(i)%y
            fz = cif%atoms(i)%z
            cif%atoms(i)%x = lat(1,1)*fx + lat(1,2)*fy + lat(1,3)*fz
            cif%atoms(i)%y = lat(2,1)*fx + lat(2,2)*fy + lat(2,3)*fz
            cif%atoms(i)%z = lat(3,1)*fx + lat(3,2)*fy + lat(3,3)*fz
        end do
        cif%positions_fractional = .false.
    end subroutine frac_to_cartesian

    ! Parse a structure file (by extension) into cif_data_t.
    subroutine parse_structure(path, cif, istat, iomsg)
        character(len=*), intent(in)  :: path
        type(cif_data_t), intent(out) :: cif
        integer, intent(out) :: istat
        character(len=*), optional, intent(out) :: iomsg
        character(len=512) :: ext
        logical :: v_ok
        character(len=256) :: v_msg
        istat = 0
        ext = lower(get_ext(path))
        select case (trim(ext))
        case ('pdb')
            call parse_pdb_inline(path, cif, istat)
            if (istat /= 0 .and. present(iomsg)) iomsg = 'Cannot parse PDB: ' // trim(path)
        case ('cell')
            call parse_cell_inline(path, cif, istat)
            if (istat /= 0 .and. present(iomsg)) iomsg = 'Cannot parse .cell: ' // trim(path)
        case default
            call parse_cif_inline(path, cif, istat)
            if (istat /= 0 .and. present(iomsg)) iomsg = 'Cannot parse structure: ' // trim(path)
        end select
        ! Post-parse sanity: reject structures that parsed without error but
        ! are physically meaningless (truncated/corrupt files, missing
        ! lattice, garbage element symbols).
        if (istat == 0) then
            call validate_structure_data(cif, v_ok, v_msg)
            if (.not. v_ok) then
                istat = IO_PARSE_ERROR
                if (present(iomsg)) iomsg = 'Structure validation failed: ' // trim(v_msg)
            end if
        end if
    end subroutine parse_structure

    ! Post-parse validation of a parsed structure. Catches corrupt or
    ! truncated input that the parsers accept without error: no atoms,
    ! non-positive lattice, or element symbols that are not 1-2 letters
    ! (first uppercase). PDB two-letter codes (e.g. "CU", "CL") pass.
    subroutine validate_structure_data(cif, ok, msg)
        type(cif_data_t), intent(in) :: cif
        logical, intent(out) :: ok
        character(len=*), intent(out) :: msg
        character(len=6) :: elem
        character(len=26) :: up, lo
        logical :: bad
        integer :: i
        ok = .true.
        msg = ''
        if (cif%n_atoms <= 0) then
            ok = .false.
            msg = 'no atoms parsed; structure file is incomplete or corrupt'
            return
        end if
        if (.not. (cif%a > 0.0_dp .and. cif%b > 0.0_dp .and. cif%c > 0.0_dp)) then
            ok = .false.
            msg = 'lattice parameters a, b, c must be positive'
            return
        end if
        up = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
        lo = 'abcdefghijklmnopqrstuvwxyz'
        do i = 1, cif%n_atoms
            ! Clean first: strips oxidation-state suffixes ("Cu0+" -> "Cu")
            ! so PDB/CIF files with oxidation-annotated symbols still pass.
            elem = trim(clean_element_symbol(cif%atoms(i)%element))
            bad = len_trim(elem) < 1 .or. len_trim(elem) > 2
            if (.not. bad) bad = index(up, elem(1:1)) == 0
            if (.not. bad .and. len_trim(elem) == 2) then
                bad = index(up, elem(2:2)) == 0 .and. index(lo, elem(2:2)) == 0
            end if
            if (bad) then
                ok = .false.
                write(msg, '(a,i0,a,a)') 'atom ', i, &
                    ' has an invalid element symbol: ', trim(cif%atoms(i)%element)
                return
            end if
        end do
    end subroutine validate_structure_data

    pure function get_ext(path) result(ext)
        character(len=*), intent(in)  :: path
        character(len=16) :: ext
        integer :: n
        ext = ''
        n = len_trim(path)
        do while (n > 0)
            if (path(n:n) == '.') then
                ext = path(n+1:)
                return
            end if
            n = n - 1
        end do
    end function get_ext

    ! Uniform energy grid.
    pure subroutine build_energy_grid(grid, e_min, e_max, npts)
        real(dp), intent(out) :: grid(:)
        real(dp), intent(in)  :: e_min, e_max
        integer, intent(in)   :: npts
        integer :: i
        do i = 1, npts
            grid(i) = e_min + real(i-1, dp) / real(npts-1, dp) * (e_max - e_min)
        end do
    end subroutine build_energy_grid


    ! ====================================================================
    !  precastep — generate .cell + .param
    ! ====================================================================
    subroutine cmd_precastep(args, nargs, rc)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        integer, intent(inout) :: rc
        type(castep_config_t) :: cfg
        type(cif_data_t) :: cif, prod_cif, interm_cif
        character(len=512) :: input, prod, interm, out_base, stem, buf, tasksel, lbl
        character(len=64) :: task
        character(len=256) :: iomsg_buf
        integer :: ios, i, kgrid(3)
        real(dp) :: rval
        logical :: ok

        rc = RC_USAGE

        if (.not. positional(args, nargs, 1, input)) then
            write(*, '(a)') 'precastep: missing input structure file (.cif/.pdb/.cell)'
            write(*, '(a)') 'ok=false'
            return
        end if

        call default_config(cfg)
        cfg%cif_file_path = trim(input)

        ! --task
        if (get_flag(args, nargs, 'task', buf)) then
            call map_task(buf, tasksel, ok)
            if (.not. ok) then
                write(*, '(a)') 'precastep: invalid --task: ' // trim(buf)
                write(*, '(a)') 'ok=false'
                return
            end if
            cfg%task_type = trim(tasksel)
        end if
        task = trim(cfg%task_type)

        ! --xc
        if (get_flag(args, nargs, 'xc', buf)) then
            cfg%xc_functional = trim(upper(buf))
        end if
        ! --cutoff
        if (get_flag(args, nargs, 'cutoff', buf)) then
            if (.not. parse_real_flag(buf, rval)) then
                write(*, '(a)') 'precastep: invalid --cutoff: ' // trim(buf)
                write(*, '(a)') 'ok=false'
                return
            end if
            cfg%cutoff_energy = rval
        end if
        ! --vdw
        if (get_flag(args, nargs, 'vdw', buf)) then
            cfg%vdw_method = trim(upper(buf))
        end if
        ! --pseudo
        if (get_flag(args, nargs, 'pseudo', buf)) then
            cfg%pseudopotential = trim(upper(buf))
        end if
        ! --kpoint / --kgrid
        if (get_flag(args, nargs, 'kpoint', buf)) then
            buf = upper(buf)
            select case (buf)
            case ('GAMMA', 'G');       cfg%kpoint_scheme = 'GAMMA'
            case ('MP', 'MONKHORST_PACK', 'MONKHORST'); cfg%kpoint_scheme = 'MONKHORST_PACK'
            case default
                write(*, '(a)') 'precastep: invalid --kpoint: ' // trim(buf)
                write(*, '(a)') 'ok=false'
                return
            end select
        end if
        if (get_flag(args, nargs, 'kgrid', buf)) then
            call parse_ivec3(buf, kgrid, ok)
            if (.not. ok) then
                write(*, '(a)') 'precastep: invalid --kgrid (expect a,b,c): ' // trim(buf)
                write(*, '(a)') 'ok=false'
                return
            end if
            cfg%kpoint_grid = kgrid
            if (cfg%kpoint_scheme == 'GAMMA') cfg%kpoint_scheme = 'MONKHORST_PACK'
        end if
        ! --scf
        if (get_flag(args, nargs, 'scf', buf)) then
            if (.not. parse_real_flag(buf, rval)) then
                write(*, '(a)') 'precastep: invalid --scf: ' // trim(buf)
                write(*, '(a)') 'ok=false'
                return
            end if
            cfg%scf_tolerance = rval
        end if
        ! --sym
        if (get_flag(args, nargs, 'sym', buf)) then
            buf = upper(buf)
            select case (buf)
            case ('NONE', 'AUTO'); cfg%sym_source = trim(buf)
            case default
                write(*, '(a)') 'precastep: invalid --sym: ' // trim(buf)
                write(*, '(a)') 'ok=false'
                return
            end select
        end if
        ! --spin
        if (has_flag(args, nargs, 'spin')) then
            cfg%spin_polarized = .true.
        end if
        ! --spectral
        if (get_flag(args, nargs, 'spectral', buf)) then
            buf = upper(buf)
            select case (buf)
            case ('BANDSTRUCTURE', 'BANDS');     cfg%spectral_task_type = 'BandStructure'
            case ('PDOS', 'BANDSTRUCTURE_PDOS'); cfg%spectral_task_type = 'BandStructure_pDOS'
            case default
                write(*, '(a)') 'precastep: invalid --spectral: ' // trim(buf)
                write(*, '(a)') 'ok=false'
                return
            end select
        end if

        ! Task auto-linkage (mirrors the interactive menu MENU_TASK logic).
        if (trim(task) == TASK_THERMODYNAMICS) then
            cfg%phonon_method      = PHONON_METHOD_FD
            cfg%phonon_fine_method = PHONON_FINE_SUPERCELL
        end if
        if (trim(task) == TASK_EFIELD) then
            cfg%pseudopotential = PSEUDO_NCP19
        end if
        if ((trim(task) == TASK_PHONON .or. trim(task) == TASK_PHONON_EFIELD) &
            .and. trim(cfg%phonon_method) == PHONON_METHOD_DFPT) then
            cfg%pseudopotential = PSEUDO_NCP19
        end if
        if (trim(task) == TASK_PHONON_EFIELD) then
            cfg%phonon_calc_lo_to_splitting = .true.
        end if
        if (trim(cfg%pseudopotential) == 'SOC19') then
            cfg%spin_polarized = .true.
        end if

        ! CINEB: parse product + intermediate
        if (trim(task) == TASK_TRANSITION_STATE) then
            if (.not. get_flag(args, nargs, 'prod', prod)) then
                write(*, '(a)') 'precastep: CINEB requires --prod <product_file>'
                write(*, '(a)') 'ok=false'
                return
            end if
            if (.not. get_flag(args, nargs, 'interm', interm)) then
                write(*, '(a)') 'precastep: CINEB requires --interm <intermediate_file>'
                write(*, '(a)') 'ok=false'
                return
            end if
            cfg%prod_file_path   = trim(prod)
            cfg%interm_file_path = trim(interm)
        end if

        ! Parse the reactant structure
        call parse_structure(trim(input), cif, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'precastep: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        if (cif%a <= 0.0_dp .or. cif%b <= 0.0_dp .or. cif%c <= 0.0_dp) then
            write(*, '(a)') 'precastep: missing/invalid cell parameters'
            write(*, '(a)') 'ok=false'
            return
        end if

        ! Symmetry expansion
        if (cif%n_symops > 1) then
            call expand_cif_symmetry(cif, ios)
            if (ios /= 0) then
                write(*, '(a)') 'precastep: symmetry expansion failed, using asymmetric unit'
            end if
        end if

        if (cif%n_atoms == 0) then
            write(*, '(a)') 'precastep: no atom data found'
            write(*, '(a)') 'ok=false'
            return
        end if

        ! CINEB product + intermediate parse & validate
        if (trim(task) == TASK_TRANSITION_STATE) then
            call parse_structure(trim(cfg%prod_file_path), prod_cif, ios, iomsg_buf)
            if (ios /= 0) then
                write(*, '(a)') 'precastep (product): ' // trim(iomsg_buf)
                write(*, '(a)') 'ok=false'
                return
            end if
            call parse_structure(trim(cfg%interm_file_path), interm_cif, ios, iomsg_buf)
            if (ios /= 0) then
                write(*, '(a)') 'precastep (intermediate): ' // trim(iomsg_buf)
                write(*, '(a)') 'ok=false'
                return
            end if
            if (prod_cif%n_atoms /= cif%n_atoms .or. interm_cif%n_atoms /= cif%n_atoms) then
                write(*, '(a)') 'precastep: CINEB requires equal atom counts ' // &
                    '(reactant/product/intermediate)'
                write(*, '(a)') 'ok=false'
                return
            end if
            call fill_cineb_atoms(cfg, prod_cif, interm_cif)
        end if

        ! Fill cfg from reactant cif
        cfg%cell_length = [cif%a, cif%b, cif%c]
        cfg%cell_angle  = [cif%alpha, cif%beta, cif%gamma]
        cfg%cartesian_coords = .not. cif%positions_fractional
        if (len_trim(cif%space_group) > 0 .and. trim(cif%space_group) /= 'P1') then
            cfg%has_space_group  = .true.
            cfg%space_group_name = trim(cif%space_group)
        end if
        cfg%num_atoms = cif%n_atoms
        allocate(cfg%atom_type(cfg%num_atoms))
        allocate(cfg%atom_x(cfg%num_atoms))
        allocate(cfg%atom_y(cfg%num_atoms))
        allocate(cfg%atom_z(cfg%num_atoms))
        do i = 1, cif%n_atoms
            cfg%atom_type(i) = trim(clean_element_symbol(cif%atoms(i)%element))
            cfg%atom_x(i)    = cif%atoms(i)%x
            cfg%atom_y(i)    = cif%atoms(i)%y
            cfg%atom_z(i)    = cif%atoms(i)%z
        end do
        cfg%cell_basis = compute_cartesian_lattice(cif%a, cif%b, cif%c, &
            cif%alpha, cif%beta, cif%gamma)

        ! Output base name
        if (get_flag(args, nargs, 'out', out_base)) then
            stem = trim(out_base)
        else
            stem = stem_of(trim(input))
            lbl = task_short(trim(task))
            stem = trim(stem) // '_' // trim(lbl)
        end if
        cfg%cell_output_path  = trim(stem) // '.cell'
        cfg%param_output_path = trim(stem) // '.param'

        call write_cell_file(trim(cfg%cell_output_path), cfg, ios, iomsg=iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'precastep: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        call write_param_file(trim(cfg%param_output_path), cfg, ios, iomsg=iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'precastep: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if

        ! Machine-readable summary
        write(*, '(a)') 'ok=true'
        write(*, '(a)') 'command=precastep'
        write(*, '(a,a)') 'task=       ', trim(task)
        write(*, '(a,i0)') 'n_atoms=    ', cif%n_atoms
        write(*, '(a,a)') 'cell_file=  ', trim(cfg%cell_output_path)
        write(*, '(a,a)') 'param_file= ', trim(cfg%param_output_path)
        rc = RC_HANDLED
    end subroutine cmd_precastep

    ! Fill CINEB product/intermediate atom arrays into cfg.
    subroutine fill_cineb_atoms(cfg, prod_cif, interm_cif)
        type(castep_config_t), intent(inout) :: cfg
        type(cif_data_t), intent(in) :: prod_cif, interm_cif
        integer :: i
        cfg%prod_num_atoms = prod_cif%n_atoms
        if (allocated(cfg%prod_atom_type)) deallocate(cfg%prod_atom_type)
        if (allocated(cfg%prod_atom_x))    deallocate(cfg%prod_atom_x)
        if (allocated(cfg%prod_atom_y))    deallocate(cfg%prod_atom_y)
        if (allocated(cfg%prod_atom_z))    deallocate(cfg%prod_atom_z)
        allocate(cfg%prod_atom_type(prod_cif%n_atoms))
        allocate(cfg%prod_atom_x(prod_cif%n_atoms))
        allocate(cfg%prod_atom_y(prod_cif%n_atoms))
        allocate(cfg%prod_atom_z(prod_cif%n_atoms))
        cfg%prod_cartesian_coords = .not. prod_cif%positions_fractional
        do i = 1, prod_cif%n_atoms
            cfg%prod_atom_type(i) = trim(clean_element_symbol(prod_cif%atoms(i)%element))
            cfg%prod_atom_x(i)    = prod_cif%atoms(i)%x
            cfg%prod_atom_y(i)    = prod_cif%atoms(i)%y
            cfg%prod_atom_z(i)    = prod_cif%atoms(i)%z
        end do

        cfg%interm_num_atoms = interm_cif%n_atoms
        if (allocated(cfg%interm_atom_type)) deallocate(cfg%interm_atom_type)
        if (allocated(cfg%interm_atom_x))    deallocate(cfg%interm_atom_x)
        if (allocated(cfg%interm_atom_y))    deallocate(cfg%interm_atom_y)
        if (allocated(cfg%interm_atom_z))    deallocate(cfg%interm_atom_z)
        allocate(cfg%interm_atom_type(interm_cif%n_atoms))
        allocate(cfg%interm_atom_x(interm_cif%n_atoms))
        allocate(cfg%interm_atom_y(interm_cif%n_atoms))
        allocate(cfg%interm_atom_z(interm_cif%n_atoms))
        cfg%interm_cartesian_coords = .not. interm_cif%positions_fractional
        do i = 1, interm_cif%n_atoms
            cfg%interm_atom_type(i) = trim(clean_element_symbol(interm_cif%atoms(i)%element))
            cfg%interm_atom_x(i)    = interm_cif%atoms(i)%x
            cfg%interm_atom_y(i)    = interm_cif%atoms(i)%y
            cfg%interm_atom_z(i)    = interm_cif%atoms(i)%z
        end do
    end subroutine fill_cineb_atoms


    ! ====================================================================
    !  bands — gap analysis + optional DOS CSV
    ! ====================================================================
    subroutine cmd_bands(args, nargs, rc)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        integer, intent(inout) :: rc
        type(bands_data_t) :: bands
        character(len=512) :: bands_path, csv_path, buf, iomsg_buf
        integer :: ios, ikpt, ispin, iband
        real(dp) :: fermi_ev, smearing, vbm, cbm, gap, e
        real(dp), allocatable :: grid(:), dos(:,:)

        rc = RC_USAGE
        if (.not. positional(args, nargs, 1, bands_path)) then
            write(*, '(a)') 'bands: missing .bands file'
            write(*, '(a)') 'ok=false'
            return
        end if
        call parse_bands_file(trim(bands_path), bands, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'bands: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        fermi_ev = bands%fermi_energy * HARTREE_TO_EV

        ! VBM (highest below E_F), CBM (lowest above E_F) across all k,spin
        vbm = -huge(1.0_dp)
        cbm =  huge(1.0_dp)
        do ikpt = 1, bands%num_kpoints
            do ispin = 1, bands%num_spin
                do iband = 1, bands%num_eigenvalues
                    e = bands%eigenvalues(iband, ikpt, ispin) * HARTREE_TO_EV
                    if (e < fermi_ev .and. e > vbm) vbm = e
                    if (e > fermi_ev .and. e < cbm) cbm = e
                end do
            end do
        end do

        write(*, '(a)') 'ok=true'
        write(*, '(a)') 'command=bands'
        write(*, '(a,es14.6)') 'fermi_eV=    ', fermi_ev
        write(*, '(a,i0)') 'n_kpoints=   ', bands%num_kpoints
        write(*, '(a,i0)') 'n_eigen=     ', bands%num_eigenvalues
        if (vbm > -huge(1.0_dp) .and. cbm < huge(1.0_dp)) then
            gap = cbm - vbm
            write(*, '(a,es14.6)') 'vbm_eV=      ', vbm
            write(*, '(a,es14.6)') 'cbm_eV=      ', cbm
            write(*, '(a,es14.6)') 'gap_eV=      ', gap
            write(*, '(a)') 'gap_type=  ' // trim(band_type_label(vbm, cbm, gap))
        else
            write(*, '(a)') 'gap_type=  metallic (no VBM/CBM found)'
        end if

        ! Optional DOS CSV
        if (get_flag(args, nargs, 'csv', csv_path)) then
            smearing = 0.1_dp
            if (get_flag(args, nargs, 'smear', buf)) &
                call try_parse_real(buf, smearing)
            allocate(grid(4001), dos(4001, bands%num_spin))
            call build_energy_grid(grid, -20.0_dp, 20.0_dp, 4001)
            call compute_total_dos(bands, grid, smearing, dos, ios, iomsg_buf)
            if (ios == 0) then
                call ensure_ext(csv_path, '.csv')
                call write_dos_csv(grid, dos, bands%num_spin, trim(csv_path), &
                    ios, iomsg_buf)
                if (ios == 0) write(*, '(a,a)') 'csv_file=   ', trim(csv_path)
            else
                write(*, '(a)') 'bands: DOS CSV failed: ' // trim(iomsg_buf)
            end if
            deallocate(grid, dos)
        end if

        call free_bands_data(bands)
        rc = RC_HANDLED
    end subroutine cmd_bands

    ! Classify a gap as metallic / semiconductor.
    pure function band_type_label(vbm, cbm, gap) result(label)
        real(dp), intent(in) :: vbm, cbm, gap
        character(len=16) :: label
        if (vbm <= -huge(1.0_dp) .or. cbm >= huge(1.0_dp) .or. gap < 0.005_dp) then
            label = 'metallic'
        else
            label = 'semiconductor'
        end if
    end function band_type_label


    ! ====================================================================
    !  dos / pdos
    ! ====================================================================
    subroutine cmd_dos(args, nargs, rc)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        integer, intent(inout) :: rc
        type(bands_data_t) :: bands
        character(len=512) :: bands_path, csv_path, buf, iomsg_buf
        integer :: ios
        real(dp) :: smearing, fermi_ev
        real(dp), allocatable :: grid(:), dos(:,:)

        rc = RC_USAGE
        if (.not. positional(args, nargs, 1, bands_path)) then
            write(*, '(a)') 'dos: missing .bands file'
            write(*, '(a)') 'ok=false'
            return
        end if
        call parse_bands_file(trim(bands_path), bands, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'dos: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        fermi_ev = bands%fermi_energy * HARTREE_TO_EV
        smearing = 0.1_dp
        if (get_flag(args, nargs, 'smear', buf)) &
            call try_parse_real(buf, smearing)

        allocate(grid(4001), dos(4001, bands%num_spin))
        call build_energy_grid(grid, -20.0_dp, 20.0_dp, 4001)
        call compute_total_dos(bands, grid, smearing, dos, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'dos: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            deallocate(grid, dos)
            call free_bands_data(bands)
            return
        end if
        write(*, '(a)') 'ok=true'
        write(*, '(a)') 'command=dos'
        write(*, '(a,es14.6)') 'fermi_eV=   ', fermi_ev
        if (get_flag(args, nargs, 'csv', csv_path)) then
            call ensure_ext(csv_path, '.csv')
            call write_dos_csv(grid, dos, bands%num_spin, trim(csv_path), &
                ios, iomsg_buf)
            if (ios == 0) then
                write(*, '(a,a)') 'csv_file=  ', trim(csv_path)
            else
                write(*, '(a)') 'dos: CSV failed: ' // trim(iomsg_buf)
            end if
        end if
        deallocate(grid, dos)
        call free_bands_data(bands)
        rc = RC_HANDLED
    end subroutine cmd_dos

    subroutine cmd_pdos(args, nargs, rc)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        integer, intent(inout) :: rc
        type(bands_data_t) :: bands
        type(pdos_data_t)  :: pdos
        character(len=512) :: prefix, bands_path, pdos_path, csv_path, buf, iomsg_buf
        integer :: ios
        real(dp) :: smearing, fermi_ev
        real(dp), allocatable :: grid(:), pdos_result(:,:,:)

        rc = RC_USAGE
        if (.not. positional(args, nargs, 1, prefix)) then
            write(*, '(a)') 'pdos: missing file prefix (e.g. Cu)'
            write(*, '(a)') 'ok=false'
            return
        end if
        prefix = trim(prefix)
        bands_path = trim(prefix) // '.bands'
        call parse_bands_file(trim(bands_path), bands, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'pdos: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        pdos_path = trim(prefix) // '.pdos_bin'
        call parse_pdos_file(trim(pdos_path), pdos, ios, iomsg_buf)
        if (ios /= 0) then
            ! Fallback to .pdos_weights
            pdos_path = trim(prefix) // '.pdos_weights'
            call parse_pdos_file(trim(pdos_path), pdos, ios, iomsg_buf)
            if (ios /= 0) then
                write(*, '(a)') 'pdos: ' // trim(iomsg_buf)
                write(*, '(a)') 'ok=false'
                call free_bands_data(bands)
                return
            end if
        end if
        fermi_ev = bands%fermi_energy * HARTREE_TO_EV
        smearing = 0.1_dp
        if (get_flag(args, nargs, 'smear', buf)) &
            call try_parse_real(buf, smearing)
        allocate(grid(4001), pdos_result(4001, N_CHANNELS, bands%num_spin))
        call build_energy_grid(grid, -20.0_dp, 20.0_dp, 4001)
        call compute_pdos(bands, pdos, grid, smearing, pdos_result, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'pdos: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            deallocate(grid, pdos_result)
            call free_bands_data(bands)
            call free_pdos_data(pdos)
            return
        end if
        write(*, '(a)') 'ok=true'
        write(*, '(a)') 'command=pdos'
        write(*, '(a,es14.6)') 'fermi_eV=    ', fermi_ev
        write(*, '(a,i0)') 'n_orbitals=  ', pdos%num_orbitals
        if (get_flag(args, nargs, 'csv', csv_path)) then
            call ensure_ext(csv_path, '.csv')
            call write_pdos_csv(grid, pdos_result(:,:,1), trim(csv_path), ios, iomsg_buf)
            if (ios == 0) then
                write(*, '(a,a)') 'csv_file=    ', trim(csv_path)
            else
                write(*, '(a)') 'pdos: CSV failed: ' // trim(iomsg_buf)
            end if
        end if
        deallocate(grid, pdos_result)
        call free_bands_data(bands)
        call free_pdos_data(pdos)
        rc = RC_HANDLED
    end subroutine cmd_pdos


    ! ====================================================================
    !  phonon_dos
    ! ====================================================================
    subroutine cmd_phonon_dos(args, nargs, rc)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        integer, intent(inout) :: rc
        type(phonon_dos_data_t) :: phdos
        character(len=512) :: phonon_path, csv_path, buf, iomsg_buf
        integer :: ios
        real(dp) :: smearing, fmin, fmax

        rc = RC_USAGE
        if (.not. positional(args, nargs, 1, phonon_path)) then
            write(*, '(a)') 'phonon_dos: missing .phonon file'
            write(*, '(a)') 'ok=false'
            return
        end if
        call parse_phonon_file(trim(phonon_path), phdos, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'phonon_dos: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        smearing = 5.0_dp
        if (get_flag(args, nargs, 'smear', buf)) &
            call try_parse_real(buf, smearing)
        fmin = max(-200.0_dp, phdos%freq_min - 50.0_dp)
        fmax = phdos%freq_max + 50.0_dp
        call compute_phonon_dos(phdos, fmin, fmax, 4001, smearing, ios, iomsg_buf)
        if (ios /= 0 .or. .not. allocated(phdos%phdos)) then
            write(*, '(a)') 'phonon_dos: failed to compute'
            write(*, '(a)') 'ok=false'
            call free_phonon_dos_data(phdos)
            return
        end if
        write(*, '(a)') 'ok=true'
        write(*, '(a)') 'command=phonon_dos'
        write(*, '(a,i0)') 'n_qpoints=  ', phdos%n_qpoints
        if (get_flag(args, nargs, 'csv', csv_path)) then
            call ensure_ext(csv_path, '.csv')
            call write_phonon_dos_csv_local(phdos, trim(csv_path), ios, iomsg_buf)
            if (ios == 0) then
                write(*, '(a,a)') 'csv_file=   ', trim(csv_path)
            else
                write(*, '(a)') 'phonon_dos: CSV failed: ' // trim(iomsg_buf)
            end if
        end if
        call free_phonon_dos_data(phdos)
        rc = RC_HANDLED
    end subroutine cmd_phonon_dos

    subroutine write_phonon_dos_csv_local(phdos, csv_file, iostat, iomsg)
        type(phonon_dos_data_t), intent(in) :: phdos
        character(len=*), intent(in) :: csv_file
        integer, intent(out) :: iostat
        character(len=*), optional, intent(out) :: iomsg
        integer :: unit, ios, i
        iostat = 0
        open(newunit=unit, file=trim(csv_file), status='replace', action='write', &
            iostat=ios)
        if (ios /= 0) then
            iostat = 1
            if (present(iomsg)) iomsg = 'Cannot write: ' // trim(csv_file)
            return
        end if
        write(unit, '(a)') '# Frequency(cm-1),PHDOS'
        do i = 1, size(phdos%phdos)
            write(unit, '(f12.4,a,es14.6)') phdos%freq_grid(i), ',', phdos%phdos(i)
        end do
        close(unit)
    end subroutine write_phonon_dos_csv_local


    ! ====================================================================
    !  ir / raman
    ! ====================================================================
    subroutine cmd_ir(args, nargs, rc)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        integer, intent(inout) :: rc
        type(vib_data_t) :: vib
        character(len=512) :: castep_path, csv_path, buf, iomsg_buf
        integer :: ios
        real(dp) :: smearing, fmin, fmax

        rc = RC_USAGE
        if (.not. positional(args, nargs, 1, castep_path)) then
            write(*, '(a)') 'ir: missing .castep file'
            write(*, '(a)') 'ok=false'
            return
        end if
        call parse_castep_vib(trim(castep_path), vib, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'ir: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        smearing = 5.0_dp
        if (get_flag(args, nargs, 'smear', buf)) &
            call try_parse_real(buf, smearing)
        fmin = max(0.0_dp, minval(vib%freq) - 50.0_dp)
        fmax = maxval(vib%freq) + 50.0_dp
        call compute_ir_spectrum(vib, fmin, fmax, 4001, smearing, ios, iomsg_buf)
        if (ios /= 0 .or. .not. allocated(vib%ir_spectrum)) then
            write(*, '(a)') 'ir: failed to compute'
            write(*, '(a)') 'ok=false'
            call free_vib_data(vib)
            return
        end if
        write(*, '(a)') 'ok=true'
        write(*, '(a)') 'command=ir'
        write(*, '(a,i0)') 'n_modes=     ', vib%n_modes
        write(*, '(a,i0)') 'ir_active=   ', &
            int(count(vib%ir_intensity > 0.0_dp .and. vib%ir_active))
        if (get_flag(args, nargs, 'csv', csv_path)) then
            call ensure_ext(csv_path, '.csv')
            call write_ir_csv_local(vib, trim(csv_path), ios, iomsg_buf)
            if (ios == 0) then
                write(*, '(a,a)') 'csv_file=    ', trim(csv_path)
            else
                write(*, '(a)') 'ir: CSV failed: ' // trim(iomsg_buf)
            end if
        end if
        call free_vib_data(vib)
        rc = RC_HANDLED
    end subroutine cmd_ir

    subroutine write_ir_csv_local(vib, csv_file, iostat, iomsg)
        type(vib_data_t), intent(in) :: vib
        character(len=*), intent(in) :: csv_file
        integer, intent(out) :: iostat
        character(len=*), optional, intent(out) :: iomsg
        integer :: unit, ios, i
        iostat = 0
        open(newunit=unit, file=trim(csv_file), status='replace', action='write', &
            iostat=ios)
        if (ios /= 0) then
            iostat = 1
            if (present(iomsg)) iomsg = 'Cannot write: ' // trim(csv_file)
            return
        end if
        write(unit, '(a)') '# Frequency(cm-1),IR_Intensity'
        do i = 1, size(vib%ir_spectrum)
            write(unit, '(f12.4,a,es14.6)') vib%freq_grid(i), ',', vib%ir_spectrum(i)
        end do
        close(unit)
    end subroutine write_ir_csv_local

    subroutine cmd_raman(args, nargs, rc)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        integer, intent(inout) :: rc
        type(vib_data_t) :: vib
        character(len=512) :: castep_path, csv_path, buf, iomsg_buf
        integer :: ios
        real(dp) :: smearing, fmin, fmax

        rc = RC_USAGE
        if (.not. positional(args, nargs, 1, castep_path)) then
            write(*, '(a)') 'raman: missing .castep file'
            write(*, '(a)') 'ok=false'
            return
        end if
        call parse_castep_vib(trim(castep_path), vib, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'raman: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        if (.not. vib%has_raman_numeric) then
            write(*, '(a)') 'raman: no numeric Raman activity column in this .castep'
            write(*, '(a)') 'ok=false'
            call free_vib_data(vib)
            return
        end if
        smearing = 5.0_dp
        if (get_flag(args, nargs, 'smear', buf)) &
            call try_parse_real(buf, smearing)
        fmin = max(0.0_dp, minval(vib%freq) - 50.0_dp)
        fmax = maxval(vib%freq) + 50.0_dp
        call compute_raman_spectrum(vib, fmin, fmax, 4001, smearing, ios, iomsg_buf)
        if (ios /= 0 .or. .not. allocated(vib%raman_spectrum)) then
            write(*, '(a)') 'raman: failed to compute'
            write(*, '(a)') 'ok=false'
            call free_vib_data(vib)
            return
        end if
        write(*, '(a)') 'ok=true'
        write(*, '(a)') 'command=raman'
        write(*, '(a,i0)') 'n_modes=      ', vib%n_modes
        if (get_flag(args, nargs, 'csv', csv_path)) then
            call ensure_ext(csv_path, '.csv')
            call write_raman_csv_local(vib, trim(csv_path), ios, iomsg_buf)
            if (ios == 0) then
                write(*, '(a,a)') 'csv_file=     ', trim(csv_path)
            else
                write(*, '(a)') 'raman: CSV failed: ' // trim(iomsg_buf)
            end if
        end if
        call free_vib_data(vib)
        rc = RC_HANDLED
    end subroutine cmd_raman

    subroutine write_raman_csv_local(vib, csv_file, iostat, iomsg)
        type(vib_data_t), intent(in) :: vib
        character(len=*), intent(in) :: csv_file
        integer, intent(out) :: iostat
        character(len=*), optional, intent(out) :: iomsg
        integer :: unit, ios, i
        iostat = 0
        open(newunit=unit, file=trim(csv_file), status='replace', action='write', &
            iostat=ios)
        if (ios /= 0) then
            iostat = 1
            if (present(iomsg)) iomsg = 'Cannot write: ' // trim(csv_file)
            return
        end if
        write(unit, '(a)') '# Frequency(cm-1),Raman_Activity'
        do i = 1, size(vib%raman_spectrum)
            write(unit, '(f12.4,a,es14.6)') vib%freq_grid(i), ',', vib%raman_spectrum(i)
        end do
        close(unit)
    end subroutine write_raman_csv_local


    ! ====================================================================
    !  thermo
    ! ====================================================================
    subroutine cmd_thermo(args, nargs, rc)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        integer, intent(inout) :: rc
        type(phonon_dos_data_t) :: phdos
        type(thermo_data_t) :: thermo
        character(len=512) :: phonon_path, csv_path, buf, iomsg_buf
        integer :: ios, n_pts
        real(dp) :: t_min, t_max

        rc = RC_USAGE
        if (.not. positional(args, nargs, 1, phonon_path)) then
            write(*, '(a)') 'thermo: missing .phonon file'
            write(*, '(a)') 'ok=false'
            return
        end if
        call parse_phonon_file(trim(phonon_path), phdos, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'thermo: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        t_min = 0.0_dp; t_max = 1000.0_dp; n_pts = 200
        if (get_flag(args, nargs, 'tmin', buf))  call try_parse_real(buf, t_min)
        if (get_flag(args, nargs, 'tmax', buf))  call try_parse_real(buf, t_max)
        if (get_flag(args, nargs, 'npts', buf))  read(buf, *, iostat=ios) n_pts
        if (t_max <= t_min) t_max = t_min + 100.0_dp
        n_pts = max(2, min(1000, n_pts))

        call compute_thermodynamics(phdos, t_min, t_max, n_pts, thermo, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'thermo: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            call free_phonon_dos_data(phdos)
            return
        end if
        write(*, '(a)') 'ok=true'
        write(*, '(a)') 'command=thermo'
        write(*, '(a,es14.6)') 'zpe_eV=     ', thermo%zpe
        if (get_flag(args, nargs, 'csv', csv_path)) then
            call ensure_ext(csv_path, '.csv')
            call write_thermo_csv_local(thermo, trim(csv_path), ios, iomsg_buf)
            if (ios == 0) then
                write(*, '(a,a)') 'csv_file=   ', trim(csv_path)
            else
                write(*, '(a)') 'thermo: CSV failed: ' // trim(iomsg_buf)
            end if
        end if
        call free_phonon_dos_data(phdos)
        call free_thermo_data(thermo)
        rc = RC_HANDLED
    end subroutine cmd_thermo

    subroutine write_thermo_csv_local(thermo, csv_file, iostat, iomsg)
        type(thermo_data_t), intent(in) :: thermo
        character(len=*), intent(in) :: csv_file
        integer, intent(out) :: iostat
        character(len=*), optional, intent(out) :: iomsg
        integer :: unit, ios, i
        iostat = 0
        open(newunit=unit, file=trim(csv_file), status='replace', action='write', &
            iostat=ios)
        if (ios /= 0) then
            iostat = 1
            if (present(iomsg)) iomsg = 'Cannot write: ' // trim(csv_file)
            return
        end if
        write(unit, '(a)') '# T(K),E_vib(eV),F_vib(eV),TS(eV),S(eV/K),Cv(eV/K)'
        do i = 1, thermo%n_temps
            write(unit, '(es12.4,5(a,es14.6))') &
                thermo%temps(i), ',', &
                thermo%energy(i) - thermo%zpe, ',', &
                thermo%free_e(i) - thermo%zpe, ',', &
                thermo%temps(i) * thermo%entropy(i), ',', &
                thermo%entropy(i), ',', &
                thermo%heat_cap(i)
        end do
        close(unit)
    end subroutine write_thermo_csv_local


    ! ====================================================================
    !  polarizability
    ! ====================================================================
    subroutine cmd_polarizability(args, nargs, rc)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        integer, intent(inout) :: rc
        type(pol_data_t) :: pol
        character(len=512) :: castep_path, cp2k_dir, buf, iomsg_buf
        integer :: ios
        real(dp) :: time_step_fs

        rc = RC_USAGE
        if (.not. positional(args, nargs, 1, castep_path)) then
            write(*, '(a)') 'polarizability: missing .castep file'
            write(*, '(a)') 'ok=false'
            return
        end if
        if (.not. positional(args, nargs, 2, cp2k_dir)) then
            write(*, '(a)') 'polarizability: missing CP2K dipole directory'
            write(*, '(a)') 'ok=false'
            return
        end if
        pol%temperature = 300.0_dp
        if (get_flag(args, nargs, 'temp', buf)) &
            call try_parse_real(buf, pol%temperature)
        time_step_fs = 1.0_dp
        if (get_flag(args, nargs, 'dt', buf)) &
            call try_parse_real(buf, time_step_fs)

        call parse_castep_file(trim(castep_path), pol%eps_inf, pol%cell_abc, &
            pol%volume_ang3, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'polarizability: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        call parse_cp2k_dipoles(trim(cp2k_dir), pol, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'polarizability: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            call free_pol_data(pol)
            return
        end if
        call unwrap_dipoles(pol)
        call compute_static_dielectric_windowed(pol, time_step_fs, ios, &
            iomsg_buf, verbose=.false.)
        if (ios /= 0) then
            write(*, '(a)') 'polarizability: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            call free_pol_data(pol)
            return
        end if
        pol%eps_static = pol%eps_inf + pol%eps_ion
        call compute_polarizability(pol)

        write(*, '(a)') 'ok=true'
        write(*, '(a)') 'command=polarizability'
        write(*, '(a,i0)') 'n_frames=   ', pol%n_frames
        write(*, '(a,i0)') 'n_unwraps=  ', pol%n_unwraps
        write(*, '(a)') 'eps_inf='
        call print_matrix(pol%eps_inf)
        write(*, '(a)') 'eps_ion='
        call print_matrix(pol%eps_ion)
        write(*, '(a)') 'eps_static='
        call print_matrix(pol%eps_static)
        write(*, '(a)') 'alpha_static='
        call print_matrix(pol%alpha_static)
        call free_pol_data(pol)
        rc = RC_HANDLED
    end subroutine cmd_polarizability

    subroutine print_matrix(m)
        real(dp), intent(in) :: m(3,3)
        integer :: i
        do i = 1, 3
            write(*, '(3f12.6)') m(1,i), m(2,i), m(3,i)
        end do
    end subroutine print_matrix


    ! ====================================================================
    !  frozen_phonon
    ! ====================================================================
    subroutine cmd_frozen_phonon(args, nargs, rc)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        integer, intent(inout) :: rc
        type(phonon_modes_data_t) :: modes_data
        type(castep_config_t) :: cfg
        character(len=512) :: phonon_path, buf, stem, mode_str, out_dir, iomsg_buf
        integer :: ios, mode_idx, j
        real(dp), allocatable :: cart_dir(:, :)
        real(dp) :: inv_lattice(3,3), max_u, mag

        rc = RC_USAGE
        if (.not. positional(args, nargs, 1, phonon_path)) then
            write(*, '(a)') 'frozen_phonon: missing .phonon file'
            write(*, '(a)') 'ok=false'
            return
        end if

        ! Mode index: --mode N (default 1)
        mode_idx = 1
        if (get_flag(args, nargs, 'mode', buf)) &
            read(buf, *, iostat=ios) mode_idx

        call parse_phonon_eigenvectors(trim(phonon_path), modes_data, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'frozen_phonon: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        if (.not. modes_data%qpoint_parsed .or. &
            sqrt(sum(modes_data%qpoint**2)) > 1.0e-6_dp) then
            write(*, '(a)') 'frozen_phonon: only Gamma (q=0) modes are supported'
            write(*, '(a)') 'ok=false'
            call free_phonon_modes_data(modes_data)
            return
        end if
        if (mode_idx < 1 .or. mode_idx > modes_data%n_branches) then
            write(*, '(a)') 'frozen_phonon: mode index out of range'
            write(*, '(a)') 'ok=false'
            call free_phonon_modes_data(modes_data)
            return
        end if

        inv_lattice = invert_lattice_3x3(transpose(modes_data%lattice_vectors))
        if (all(abs(inv_lattice) < 1.0e-30_dp)) then
            write(*, '(a)') 'frozen_phonon: singular lattice in .phonon header'
            write(*, '(a)') 'ok=false'
            call free_phonon_modes_data(modes_data)
            return
        end if

        ! Mass-weighted Cartesian displacement, normalized to max|u| = 1.
        allocate(cart_dir(3, modes_data%n_ions))
        do j = 1, modes_data%n_ions
            if (modes_data%ion_masses(j) > 0.0_dp) then
                cart_dir(1,j) = modes_data%modes(mode_idx)%eigenvectors(j,1) / &
                    sqrt(modes_data%ion_masses(j))
                cart_dir(2,j) = modes_data%modes(mode_idx)%eigenvectors(j,3) / &
                    sqrt(modes_data%ion_masses(j))
                cart_dir(3,j) = modes_data%modes(mode_idx)%eigenvectors(j,5) / &
                    sqrt(modes_data%ion_masses(j))
            else
                cart_dir(:,j) = 0.0_dp
            end if
        end do
        max_u = 0.0_dp
        do j = 1, modes_data%n_ions
            mag = sqrt(sum(cart_dir(:,j)**2))
            max_u = max(max_u, mag)
        end do
        if (max_u < 1.0e-12_dp) then
            write(*, '(a)') 'frozen_phonon: zero-length eigenvector for this mode'
            write(*, '(a)') 'ok=false'
            deallocate(cart_dir)
            call free_phonon_modes_data(modes_data)
            return
        end if
        cart_dir = cart_dir / max_u

        call default_config(cfg)
        call frozen_phonon_populate_cfg(modes_data, cfg)
        cfg%cif_file_path = trim(phonon_path)
        cfg%task_type     = 'SINGLEPOINT'
        cfg%sym_source    = 'NONE'
        if (get_flag(args, nargs, 'xc', buf)) &
            cfg%xc_functional = trim(upper(buf))
        if (get_flag(args, nargs, 'cutoff', buf)) &
            call try_parse_real(buf, cfg%cutoff_energy)
        if (get_flag(args, nargs, 'kpoint', buf)) &
            cfg%kpoint_scheme = trim(upper(buf))

        stem = stem_of(trim(phonon_path))
        mode_str = frozen_phonon_int_str(mode_idx)
        if (get_flag(args, nargs, 'out', out_dir)) then
            call frozen_phonon_write_inputs(cfg, modes_data, mode_idx, cart_dir, &
                inv_lattice, trim(stem), trim(mode_str), out_base=trim(out_dir))
        else
            call frozen_phonon_write_inputs(cfg, modes_data, mode_idx, cart_dir, &
                inv_lattice, trim(stem), trim(mode_str))
        end if

        write(*, '(a)') 'ok=true'
        write(*, '(a)') 'command=frozen_phonon'
        write(*, '(a,i0)') 'mode=        ', mode_idx
        if (get_flag(args, nargs, 'out', out_dir)) then
            write(*, '(a)') 'output_dir=  ' // trim(out_dir) // &
                '/' // trim(stem) // '_mode' // trim(mode_str)
        else
            write(*, '(a)') 'output_dir=  frozen_phonon/' // trim(stem) // &
                '_mode' // trim(mode_str)
        end if
        deallocate(cart_dir)
        call free_phonon_modes_data(modes_data)
        rc = RC_HANDLED
    end subroutine cmd_frozen_phonon


    ! ====================================================================
    !  convert
    ! ====================================================================
    subroutine cmd_convert(args, nargs, rc)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        integer, intent(inout) :: rc
        type(cif_data_t) :: cif
        character(len=512) :: in_path, out_path, fmt, buf, iomsg_buf
        integer :: ios

        rc = RC_USAGE
        if (.not. positional(args, nargs, 1, in_path)) then
            write(*, '(a)') 'convert: missing input structure file'
            write(*, '(a)') 'ok=false'
            return
        end if
        if (.not. get_flag(args, nargs, 'to', buf)) then
            write(*, '(a)') 'convert: missing --to cif|pdb|cell'
            write(*, '(a)') 'ok=false'
            return
        end if
        fmt = lower(buf)
        call parse_structure(trim(in_path), cif, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'convert: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        if (get_flag(args, nargs, 'out', out_path)) then
            out_path = trim(out_path)
        else
            out_path = stem_of(trim(in_path)) // '_' // trim(fmt)
            select case (trim(fmt))
            case ('cif');  out_path = trim(out_path) // '.cif'
            case ('pdb');  out_path = trim(out_path) // '.pdb'
            case ('cell'); out_path = trim(out_path) // '.cell'
            end select
        end if

        ! PDB and .cell require Cartesian coordinates; CIF keeps input form.
        select case (trim(fmt))
        case ('pdb', 'cell')
            call frac_to_cartesian(cif)
        end select

        select case (trim(fmt))
        case ('cif')
            call write_cif_file(cif, trim(out_path), ios, iomsg_buf)
        case ('pdb')
            call write_pdb_file(cif, trim(out_path), ios, iomsg_buf)
        case ('cell')
            call write_cell_simple(cif, trim(out_path), ios, iomsg_buf)
        case default
            write(*, '(a)') 'convert: invalid --to: ' // trim(buf)
            write(*, '(a)') 'ok=false'
            return
        end select
        if (ios /= 0) then
            write(*, '(a)') 'convert: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        write(*, '(a)') 'ok=true'
        write(*, '(a)') 'command=convert'
        write(*, '(a,a)') 'out_file=  ', trim(out_path)
        rc = RC_HANDLED
    end subroutine cmd_convert


    ! ====================================================================
    !  structure_json / structure_export
    ! ====================================================================
    subroutine cmd_structure_json(args, nargs, rc)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        integer, intent(inout) :: rc
        type(cif_data_t) :: cif
        character(len=512) :: in_path, out_path, iomsg_buf
        integer :: ios

        rc = RC_USAGE
        if (.not. positional(args, nargs, 1, in_path)) then
            write(*, '(a)') 'structure_json: missing input structure file'
            write(*, '(a)') 'ok=false'
            return
        end if
        call parse_structure(trim(in_path), cif, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'structure_json: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        if (get_flag(args, nargs, 'out', out_path)) then
            out_path = trim(out_path)
        else
            out_path = stem_of(trim(in_path))
            out_path = trim(out_path) // '_crystal.json'
        end if
        call write_crystal_json_cif(cif, trim(out_path), ios)
        if (ios /= 0) then
            write(*, '(a)') 'structure_json: failed to write JSON'
            write(*, '(a)') 'ok=false'
            return
        end if
        write(*, '(a)') 'ok=true'
        write(*, '(a)') 'command=structure_json'
        write(*, '(a,a)') 'out_file=  ', trim(out_path)
        rc = RC_HANDLED
    end subroutine cmd_structure_json

    subroutine cmd_structure_export(args, nargs, rc)
        character(len=512), intent(in) :: args(:)
        integer, intent(in) :: nargs
        integer, intent(inout) :: rc
        type(cif_data_t) :: cif
        character(len=512) :: in_path, out_path, fmt, buf, iomsg_buf
        integer :: ios
        logical :: modified

        rc = RC_USAGE
        if (.not. positional(args, nargs, 1, in_path)) then
            write(*, '(a)') 'structure_export: missing input JSON file'
            write(*, '(a)') 'ok=false'
            return
        end if
        if (.not. get_flag(args, nargs, 'to', buf)) then
            write(*, '(a)') 'structure_export: missing --to cif|pdb|cell'
            write(*, '(a)') 'ok=false'
            return
        end if
        fmt = lower(buf)
        call read_crystal_json_to_cif(trim(in_path), cif, modified, ios, iomsg_buf)
        if (ios /= 0) then
            write(*, '(a)') 'structure_export: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        if (get_flag(args, nargs, 'out', out_path)) then
            out_path = trim(out_path)
        else
            out_path = stem_of(trim(in_path))
            out_path = trim(out_path)
            select case (trim(fmt))
            case ('cif');  out_path = trim(out_path) // '.cif'
            case ('pdb');  out_path = trim(out_path) // '.pdb'
            case ('cell'); out_path = trim(out_path) // '.cell'
            end select
        end if
        ! PDB and .cell outputs require Cartesian coordinates
        select case (trim(fmt))
        case ('pdb', 'cell')
            call frac_to_cartesian(cif)
        end select
        select case (trim(fmt))
        case ('cif')
            call write_cif_file(cif, trim(out_path), ios, iomsg_buf)
        case ('pdb')
            call write_pdb_file(cif, trim(out_path), ios, iomsg_buf)
        case ('cell')
            call write_cell_simple(cif, trim(out_path), ios, iomsg_buf)
        case default
            write(*, '(a)') 'structure_export: invalid --to: ' // trim(buf)
            write(*, '(a)') 'ok=false'
            return
        end select
        if (ios /= 0) then
            write(*, '(a)') 'structure_export: ' // trim(iomsg_buf)
            write(*, '(a)') 'ok=false'
            return
        end if
        write(*, '(a)') 'ok=true'
        write(*, '(a)') 'command=structure_export'
        write(*, '(a,a)') 'out_file=  ', trim(out_path)
        rc = RC_HANDLED
    end subroutine cmd_structure_export


    ! ====================================================================
    !  usage
    ! ====================================================================
    subroutine print_usage()
        write(*, '(a)') 'CASTEP_Suite headless subcommands:'
        write(*, '(a)') '  precastep <in> [--task N] [--xc S] [--cutoff eV] [--vdw S] [--pseudo S]'
        write(*, '(a)') '          [--kpoint S] [--kgrid a,b,c] [--scf eV] [--sym S] [--spin]'
        write(*, '(a)') '          [--spectral bandstructure|pdos] [--prod F] [--interm F] [--out BASE]'
        write(*, '(a)') '  bands <in.bands> [--csv OUT] [--smear eV]'
        write(*, '(a)') '  dos <in.bands> [--smear eV] [--csv OUT]'
        write(*, '(a)') '  pdos <PREFIX> [--smear eV] [--csv OUT]'
        write(*, '(a)') '  phonon_dos <in.phonon> [--smear cm-1] [--csv OUT]'
        write(*, '(a)') '  ir <in.castep> [--smear cm-1] [--csv OUT]'
        write(*, '(a)') '  raman <in.castep> [--smear cm-1] [--csv OUT]'
        write(*, '(a)') '  thermo <in.phonon> [--tmin K] [--tmax K] [--npts N] [--csv OUT]'
        write(*, '(a)') '  polarizability <in.castep> <cp2k_dir> [--temp K] [--dt fs]'
        write(*, '(a)') '  frozen_phonon <in.phonon> [--mode N] [--xc S] [--cutoff eV] [--out DIR]'
        write(*, '(a)') '  convert <in> --to cif|pdb|cell [--out FILE]'
        write(*, '(a)') '  structure_json <in> [--out FILE.json]'
        write(*, '(a)') '  structure_export <in.json> --to cif|pdb|cell [--out FILE]'
        write(*, '(a)') '  (no arguments -> interactive menu)'
    end subroutine print_usage

end module headless_cli
