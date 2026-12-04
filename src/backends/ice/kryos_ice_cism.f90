module kryos_ice_cism
    ! ice backend CISM (Glissade), built with cism=1; otherwise kryos_ice_cism_stub.f90 provides this
    ! module (docs/backend-cism.md, docs/dev/cism-backend-design.md). Goes through cism_api only, the
    ! host interface of the CISM fork (fesmc/CISM, branch kryos-api); never model%... itself.
    !
    ! CISM's config file (instance key `config`) gives the physics, which the instance's CISM groups of
    ! the par file override (instance key `cism_groups`: &<cism_groups>_<section>, one per CISM section,
    ! e.g. &cism_ant_basal_physics); kryos sets the grid ([grid] ewn nsn dew dns), the time step
    ! ([time] dt = dt_cism), the start time and the output file, which the groups cannot set. CISM
    ! stops on any section or key of the config that it does not read (cism_init strict). The initial
    ! fields are passed in memory: the reference topography at init, then again at PASS_STATE with the
    ! prepared boundary (surface temperature, smb, heat flux), as Yelmo's state is initialised from its
    ! boundary. A restart starts CISM again from its own restart file (cism_end, cism_init).
    !
    ! Units (CISM's in cism_api): smb kg m-2 yr-1 = mm w.e. yr-1 (smb_input_units = mm_we_per_yr);
    ! T_srf K -> artm degC; bmb_shlf kg m-2 yr-1 (+ = gain) -> bmlt_float m ice yr-1 (+ = melt,
    ! bmlt_float_method = file); Q_geo W m-2 (+ = into the ice) -> bheatflx (+ = down);
    ! sea level: eus = 0, topg = z_bed - z_sl (only the gradient of z_sl enters the dynamics), and the
    ! exports z_bed, z_srf are unfolded with z_sl. Mass fluxes use CISM's ice density (cism%rhoi).
    ! CISM runs on one MPI rank (cism_process_init with the first instance).

    use, intrinsic :: iso_fortran_env, only: int64
    use precision,       only: dp
    use fesm_log,        only: LOG_INFO, log_msg, fesm_error, to_str
    use fesm_fields,     only: fields_get, fields_put
    use nml,             only: nml_read, nml_has_param, nml_replace, nml_group_names, nml_group_keys, nml_key_len, &
                               nml_group_len
    use kryos_component, only: init_ctx_t, step_time_t, constraints_t, component_write_output, &
                               component_optional, NAME_LEN, PATH_LEN, &
                               PASS_INIT, PASS_GEOMETRY, PASS_STATE, PASS_SPINUP, PASS_RESTART
    use kryos_ice,       only: ice_t, ice_opt_t
    use cism_api,        only: cism_t, cism_setting_t, cism_process_init, cism_init, cism_set_forcing, cism_set_bed, &
                               cism_run, cism_diagnose, cism_get_state, cism_get_fluxes, cism_write_output, &
                               cism_write_restart, cism_end

    implicit none

    private
    public :: cism_ice_t, cism_ice_constraints

    real(dp), parameter :: T0_K     = 273.15_dp      ! [K] 0 degC
    real(dp), parameter :: KG_TO_GT = 1.0e-12_dp

    logical, save :: process_ready = .false.        ! cism_process_init called (once for all instances)

    type, extends(ice_t) :: cism_ice_t
        type(cism_t) :: cism
        character(len=PATH_LEN) :: config = ""      ! CISM config file (physics), {domain} and {grid_name} replaced
        type(cism_setting_t), allocatable :: par_settings(:)   ! from the instance's CISM groups of the par file
        real(dp) :: dt_cism = 1.0_dp                ! [yr] CISM time step
        character(len=PATH_LEN) :: out_file = ""    ! CISM's [CF output] file of the stream `cism`, "" = none
        character(len=512) :: cism_vars = ""        ! its variables (CISM names)
        real(dp), allocatable :: x1(:), y1(:)        ! [m] cell centres
        real(dp), allocatable :: z_bed(:,:), z_sl(:,:)            ! the imported bed and sea level
        real(dp), allocatable :: topg(:,:), artm(:,:), smb(:,:), bmlt(:,:), bheatflx(:,:)   ! CISM's boundary
        real(dp), allocatable :: z_bed_ref(:,:), H_ice_ref(:,:)   ! the reference topography (static)
        real(dp) :: t_Q_geo = -huge(1.0_dp)          ! publication time of Q_geo last copied
        logical  :: has_bheatflx = .false.
        integer(int64) :: tick_prepared = -1         ! clock tick (st%tick) of the last prepare
    contains
        procedure :: init          => cism_init_
        procedure :: init_state    => cism_init_state_
        procedure :: prepare       => cism_prepare_
        procedure :: update        => cism_update_
        procedure :: flotation     => cism_flotation_
        procedure :: restart_write => cism_restart_write_
        procedure :: restart_read  => cism_restart_read_
        procedure :: write_output  => cism_write_output_
        procedure :: end           => cism_end_
    end type cism_ice_t

contains

    function cism_ice_constraints() result(con)
        ! Any grid, several instances (one process, one MPI rank), regional, with a restart file.
        type(constraints_t) :: con
        con = constraints_t(build_flag="cism=1")
    end function cism_ice_constraints

    ! =========================================================================
    ! Bindings
    ! =========================================================================

    subroutine cism_init_(self, ctx)
        ! The instance group, the grid, the reference topography; CISM initialised from them.
        class(cism_ice_t), intent(inout) :: self
        type(init_ctx_t),  intent(in)    :: ctx

        character(len=*), parameter :: proc = "kryos_ice_cism::init"

        self%prec = dp
        self%caps%has_flotation = .true.
        self%nx = ctx%grid%G%nx
        self%ny = ctx%grid%G%ny
        self%opt = ice_opt_t(Q_geo=.true., z_bed_ref=.true., H_ice_ref=.true., footprint=.true., H_ice_pd=.true., &
                             H_grnd=.true.)
        call component_optional(self, "bmb_shlf")

        call group_read(self, ctx)

        if (.not. (allocated(ctx%ref%z_bed) .and. allocated(ctx%ref%H_ice))) then
            call fesm_error(proc, "reference topography incomplete", "instance "//trim(self%name)// &
                            ": z_bed and H_ice are needed on grid `"//trim(self%grid)//"`")
        end if
        self%z_bed_ref = ctx%ref%z_bed
        self%H_ice_ref = ctx%ref%H_ice
        self%x1 = ctx%grid%G%x * ctx%grid%cs%xy_conv
        self%y1 = ctx%grid%G%y * ctx%grid%cs%xy_conv

        allocate(self%z_bed(self%nx, self%ny), self%z_sl(self%nx, self%ny), self%topg(self%nx, self%ny), &
                 self%artm(self%nx, self%ny), self%smb(self%nx, self%ny), self%bmlt(self%nx, self%ny), &
                 self%bheatflx(self%nx, self%ny))
        self%z_bed = self%z_bed_ref
        self%z_sl  = 0.0_dp
        self%topg  = self%z_bed_ref
        self%artm  = 0.0_dp
        self%smb   = 0.0_dp
        self%bmlt  = 0.0_dp
        self%bheatflx = 0.0_dp

        if (.not. process_ready) then
            call cism_process_init(log_file="cism.log")
            process_ready = .true.
        end if
        call start(self, ctx%time, thck=self%H_ice_ref)

        call log_msg(LOG_INFO, "kryos_ice_cism", "CISM "//trim(self%config)//": "//to_str(self%nx)//" x "// &
                     to_str(self%ny)//", dx "//to_str(self%cism%dx)//" m, dt "//to_str(self%cism%tinc)// &
                     " yr, rhoi "//to_str(self%cism%rhoi)//", rhoo "//to_str(self%cism%rhoo), &
                     "instance "//trim(self%name))
    end subroutine cism_init_

    subroutine cism_init_state_(self, st, pass)
        ! PASS_INIT: every INSTANT export of the state as initialised. PASS_GEOMETRY: the bed and sea
        ! level of geo, the diagnostic solve on them, the geometry. PASS_STATE (after prepare): CISM
        ! started again from the current thickness and the prepared boundary, so that its temperature
        ! is initialised from the surface temperature and heat flux. PASS_SPINUP: the exports of the
        ! initial state, the MEAN ones zero (no step yet). PASS_RESTART: nothing (restart_read
        ! started CISM from its restart file, the core restored the exports; prepare sets the boundary
        ! before the next step).
        class(cism_ice_t), intent(inout) :: self
        type(step_time_t), intent(in)    :: st
        integer,           intent(in)    :: pass

        real(dp), allocatable :: H(:,:)

        select case (pass)
        case (PASS_INIT)
            call exports_static(self, st%t1)
            call exports_geometry(self, st%t1)
        case (PASS_GEOMETRY)
            call bed_from_imports(self)
            call cism_set_bed(self%cism, topg=self%topg, eus=0.0_dp)
            call cism_diagnose(self%cism)
            call exports_geometry(self, st%t1)
        case (PASS_STATE)
            allocate(H(self%nx, self%ny))
            call cism_get_state(self%cism, thck=H)
            call cism_end(self%cism)
            call start(self, st%t1, thck=H, boundary=.true.)
            call exports_geometry(self, st%t1)
        case (PASS_SPINUP)
            call exports_geometry(self, st%t1)
            call exports_rates(self, st)
        case (PASS_RESTART)
        end select
    end subroutine cism_init_state_

    subroutine cism_prepare_(self, st)
        ! The imports of the step into CISM's boundary (forcing, bed and sea level).
        class(cism_ice_t), intent(inout) :: self
        type(step_time_t), intent(in)    :: st

        call boundary_from_imports(self)
        if (self%has_bheatflx) then
            call cism_set_forcing(self%cism, smb=self%smb, artm=self%artm, bmlt_float=self%bmlt, &
                                  bheatflx=self%bheatflx)
        else
            call cism_set_forcing(self%cism, smb=self%smb, artm=self%artm, bmlt_float=self%bmlt)
        end if
        call cism_set_bed(self%cism, topg=self%topg, eus=0.0_dp)
        self%tick_prepared = st%tick
    end subroutine cism_prepare_

    subroutine cism_update_(self, st)
        ! cism_run from t0 to t1 (a whole number of CISM steps) on the prepared boundary; every export.
        class(cism_ice_t), intent(inout) :: self
        type(step_time_t), intent(in)    :: st

        character(len=*), parameter :: proc = "kryos_ice_cism::update"
        real(dp) :: n

        if (st%tick /= self%tick_prepared) then
            call fesm_error(proc, "the boundary was not prepared for this step", "instance "//trim(self%name)// &
                            ": clock tick "//to_str(st%tick)//", last prepared at tick "//to_str(self%tick_prepared)// &
                            "; the run sequence must call domain_prepare before the update")
        end if
        if (abs(self%cism%time - st%t0) > 1.0e-6_dp*self%cism%tinc) then
            call fesm_error(proc, "CISM's time is not the start of the step", "instance "//trim(self%name)// &
                            ": CISM at "//to_str(self%cism%time)//" yr, step from "//to_str(st%t0)//" yr")
        end if
        n = (st%t1 - st%t0) / self%cism%tinc
        if (abs(n - nint(n)) > 1.0e-6_dp) then
            call fesm_error(proc, "the step is not a whole number of CISM time steps", "instance "// &
                            trim(self%name)//": step "//to_str(st%t1 - st%t0)//" yr, dt_cism "// &
                            to_str(self%cism%tinc)//" yr; the instance's dt (or the run's dtt) must be a multiple")
        end if
        call cism_run(self%cism, st%t1)
        call exports_geometry(self, st%t1)
        call exports_rates(self, st)
    end subroutine cism_update_

    subroutine cism_flotation_(self, H, z_bed, z_sl, f_grnd)
        ! Binary flotation with CISM's densities: grounded where rhoi H >= rhoo (z_sl - z_bed). CISM's own
        ! f_ground_cell of its geometry (subgrid, grounding_line_param) is the export f_grnd.
        class(cism_ice_t), intent(in)  :: self
        real(dp),          intent(in)  :: H(:,:), z_bed(:,:), z_sl(:,:)
        real(dp),          intent(out) :: f_grnd(:,:)
        f_grnd = merge(1.0_dp, 0.0_dp, self%cism%rhoi*H >= self%cism%rhoo*(z_sl - z_bed))
    end subroutine cism_flotation_

    subroutine cism_restart_write_(self, dir, t)
        ! <dir>/<instance>_restart.nc: CISM's restart file (its 'restart' variables).
        class(cism_ice_t), intent(inout) :: self
        character(len=*),  intent(in)    :: dir
        real(dp),          intent(in)    :: t
        call time_check(self, t, "kryos_ice_cism::restart_write")
        call cism_write_restart(self%cism, restart_file(self, dir))
    end subroutine cism_restart_write_

    subroutine cism_restart_read_(self, dir, t)
        ! CISM started again from its restart file, which replaces the cold init of init.
        class(cism_ice_t), intent(inout) :: self
        character(len=*),  intent(in)    :: dir
        real(dp),          intent(in)    :: t

        character(len=*), parameter :: proc = "kryos_ice_cism::restart_read"
        character(len=:), allocatable :: file
        logical :: exists

        file = restart_file(self, dir)
        inquire(file=file, exist=exists)
        if (.not. exists) call fesm_error(proc, "restart file missing", "instance "//trim(self%name)//": "//file)
        call cism_end(self%cism)
        call start(self, t, restart=file)
        call time_check(self, t, proc)
    end subroutine cism_restart_read_

    subroutine cism_write_output_(self, file, t, stream, init)
        ! Stream `cism` (out_cism): CISM's own output file, a record now; any other: the default writer.
        class(cism_ice_t), intent(inout) :: self
        character(len=*),  intent(in)    :: file, stream
        real(dp),          intent(in)    :: t
        logical,           intent(in)    :: init

        character(len=*), parameter :: proc = "kryos_ice_cism::write_output"

        select case (trim(stream))
        case ("cism")
            if (base_name(file) /= trim(self%out_file)) then
                call fesm_error(proc, "stream `cism` writes CISM's own output file", "instance "//trim(self%name)// &
                                ": the core's file `"//trim(file)//"` is not CISM's `"//trim(self%out_file)//"`")
            end if
            call time_check(self, t, proc)
            call cism_write_output(self%cism, force=.true.)
        case default
            call component_write_output(self, file, t, stream, init)
        end select
    end subroutine cism_write_output_

    subroutine cism_end_(self)
        class(cism_ice_t), intent(inout) :: self
        call cism_end(self%cism)
    end subroutine cism_end_

    ! =========================================================================
    ! Helpers
    ! =========================================================================

    subroutine group_read(self, ctx)
        ! The keys of the instance group (template [ice_cism] of input/kryos_defaults.nml).
        class(cism_ice_t), intent(inout) :: self
        type(init_ctx_t),  intent(in)    :: ctx

        character(len=*), parameter :: proc = "kryos_ice_cism::init"
        character(len=NAME_LEN) :: out_cism, cism_groups
        logical :: exists

        out_cism = "none"
        cism_groups = ""
        if (nml_has_param(ctx%par_file, ctx%instance, "config"))   call nml_read(ctx%par_file, ctx%instance, "config", self%config)
        if (nml_has_param(ctx%par_file, ctx%instance, "cism_groups")) &
            call nml_read(ctx%par_file, ctx%instance, "cism_groups", cism_groups)
        if (nml_has_param(ctx%par_file, ctx%instance, "dt_cism"))  call nml_read(ctx%par_file, ctx%instance, "dt_cism", self%dt_cism)
        if (nml_has_param(ctx%par_file, ctx%instance, "out_cism")) call nml_read(ctx%par_file, ctx%instance, "out_cism", out_cism)
        if (nml_has_param(ctx%par_file, ctx%instance, "cism_vars")) &
            call nml_read(ctx%par_file, ctx%instance, "cism_vars", self%cism_vars)

        call nml_replace(self%config, "{domain}",    trim(ctx%domain))
        call nml_replace(self%config, "{grid_name}", trim(ctx%grid_name))
        inquire(file=trim(self%config), exist=exists)
        if (.not. exists) call fesm_error(proc, "CISM config file missing", "instance "//trim(self%name)// &
                                          ": config = '"//trim(self%config)//"'")
        if (.not. (self%dt_cism > 0.0_dp)) call fesm_error(proc, "dt_cism must be > 0", "instance "//trim(self%name))

        self%out_file = ""
        if (len_trim(out_cism) > 0 .and. trim(out_cism) /= "none") self%out_file = trim(self%name)//"_cism.nc"

        call cism_groups_read(self, ctx%par_file, trim(cism_groups))
    end subroutine group_read

    subroutine cism_groups_read(self, par_file, prefix)
        ! The CISM settings of the groups &<prefix>_<section> of the par file: each key of such a group
        ! is `key = value` of CISM's [section]. Values go to CISM as text (quotes removed, commas of a
        ! list as spaces). The settings kryos makes (grid, time, CF sections) are refused here.
        class(cism_ice_t), intent(inout) :: self
        character(len=*),  intent(in)    :: par_file
        character(len=*),  intent(in)    :: prefix

        character(len=*), parameter :: proc = "kryos_ice_cism::init"
        character(len=nml_group_len), allocatable :: groups(:)
        character(len=nml_key_len),   allocatable :: keys(:)
        character(len=256) :: value
        character(len=:), allocatable :: section
        integer :: i, j, n

        allocate(self%par_settings(0))
        if (len(prefix) == 0) return

        groups = nml_group_names(par_file)
        n = 0
        do i = 1, size(groups)
            if (index(trim(groups(i)), prefix//"_") /= 1) cycle
            n = n + 1
            section = groups(i)(len(prefix)+2:len_trim(groups(i)))
            if (index(section, "cf") == 1) &       ! [CF ...]: spaces in CISM's names; kryos writes [CF output]
                call fesm_error(proc, "CISM's [CF ...] sections cannot be set by a group", &
                                "instance "//trim(self%name)//": group &"//trim(groups(i)))
            keys = nml_group_keys(par_file, trim(groups(i)))
            do j = 1, size(keys)
                if (reserved(section, trim(keys(j)))) &
                    call fesm_error(proc, "kryos sets ["//section//"] "//trim(keys(j))//" itself", &
                                    "instance "//trim(self%name)//": group &"//trim(groups(i)))
                value = ""
                call nml_read(par_file, trim(groups(i)), trim(keys(j)), value)
                value = cism_value(value)
                self%par_settings = [ self%par_settings, cism_setting_t(section, trim(keys(j)), trim(value)) ]
                call log_msg(LOG_INFO, "kryos_ice_cism", "["//section//"] "//trim(keys(j))//" = "//trim(value)// &
                             " (&"//trim(groups(i))//")", "instance "//trim(self%name))
            end do
        end do
        if (n == 0) call fesm_error(proc, "no group &"//prefix//"_<section> in the par file", &
                                    "instance "//trim(self%name)//": cism_groups = '"//prefix//"'")
    end subroutine cism_groups_read

    logical function reserved(section, key)
        ! A setting that start makes from the instance (grid, time step, start and end time).
        character(len=*), intent(in) :: section, key
        reserved = (section == "grid" .and. (key == "ewn" .or. key == "nsn" .or. key == "dew" .or. key == "dns")) &
              .or. (section == "time" .and. (key == "dt" .or. key == "tstart" .or. key == "tend"))
    end function reserved

    function cism_value(raw) result(v)
        ! A namelist value as CISM's text: quotes removed, the commas of a list as spaces.
        character(len=*), intent(in) :: raw
        character(len=len(raw)) :: v
        integer :: k
        v = raw
        do k = 1, len_trim(v)
            if (v(k:k) == '"' .or. v(k:k) == "'" .or. v(k:k) == ",") v(k:k) = " "
        end do
        v = adjustl(v)
    end function cism_value

    subroutine start(self, time, thck, boundary, restart)
        ! cism_init with kryos' grid, time step and output file: from the reference topography and
        ! thickness thck, with the prepared boundary if boundary, or from a CISM restart file.
        class(cism_ice_t), intent(inout) :: self
        real(dp),          intent(in)    :: time
        real(dp),          intent(in), optional :: thck(:,:)
        logical,           intent(in), optional :: boundary
        character(len=*),  intent(in), optional :: restart

        type(cism_setting_t), allocatable :: s(:)
        logical :: bnd

        bnd = .false.
        if (present(boundary)) bnd = boundary

        s = [ self%par_settings, &                      ! the par file's, then kryos' own
              cism_setting_t("grid", "ewn", to_str(self%nx)), &
              cism_setting_t("grid", "nsn", to_str(self%ny)), &
              cism_setting_t("grid", "dew", real_str(self%x1(2) - self%x1(1))), &
              cism_setting_t("grid", "dns", real_str(self%y1(2) - self%y1(1))), &
              cism_setting_t("time", "dt",  real_str(self%dt_cism)), &
              cism_setting_t("time", "tend", "1.0e12") ]
        if (len_trim(self%out_file) > 0) then
            s = [ s, cism_setting_t("CF output", "name", trim(self%out_file)), &
                     cism_setting_t("CF output", "frequency", "1.0e12"), &
                     cism_setting_t("CF output", "variables", trim(self%cism_vars)) ]
        end if

        if (present(restart)) then
            call cism_init(self%cism, trim(self%config), time=time, settings=s, strict=.true., restart_file=restart)
        else if (bnd .and. self%has_bheatflx) then
            call cism_init(self%cism, trim(self%config), time=time, settings=s, strict=.true., x1=self%x1, y1=self%y1, &
                           topg=self%topg, thck=thck, artm=self%artm, smb=self%smb, bheatflx=self%bheatflx)
        else if (bnd) then
            call cism_init(self%cism, trim(self%config), time=time, settings=s, strict=.true., x1=self%x1, y1=self%y1, &
                           topg=self%topg, thck=thck, artm=self%artm, smb=self%smb)
        else
            call cism_init(self%cism, trim(self%config), time=time, settings=s, strict=.true., x1=self%x1, y1=self%y1, &
                           topg=self%topg, thck=thck)
        end if
        if (bnd) then                                   ! the rest of the prepared boundary
            call cism_set_forcing(self%cism, bmlt_float=self%bmlt)
            call cism_set_bed(self%cism, eus=0.0_dp)
        end if
        if (self%cism%nx /= self%nx .or. self%cism%ny /= self%ny) then
            call fesm_error("kryos_ice_cism::init", "CISM's grid is not the instance grid", "instance "// &
                            trim(self%name)//": CISM "//to_str(self%cism%nx)//" x "//to_str(self%cism%ny))
        end if
    end subroutine start

    subroutine bed_from_imports(self)
        ! z_bed, z_sl of geo -> topg = z_bed - z_sl (eus = 0).
        class(cism_ice_t), intent(inout) :: self
        call fields_get(self%imports, self%hi_z_bed, self%z_bed)
        call fields_get(self%imports, self%hi_z_sl,  self%z_sl)
        self%topg = self%z_bed - self%z_sl
    end subroutine bed_from_imports

    subroutine boundary_from_imports(self)
        ! Every wired import in CISM's units; the static Q_geo when its publication time changed.
        class(cism_ice_t), intent(inout) :: self

        call bed_from_imports(self)
        call fields_get(self%imports, self%hi_smb,   self%smb)                 ! kg m-2 yr-1 = mm w.e. yr-1
        call fields_get(self%imports, self%hi_T_srf, self%artm)
        self%artm = self%artm - T0_K
        if (wired(self, self%hi_bmb_shlf)) then
            call fields_get(self%imports, self%hi_bmb_shlf, self%bmlt)
            self%bmlt = -self%bmlt / self%cism%rhoi                            ! m ice yr-1, + = melt
        end if
        if (changed(self, self%hi_Q_geo, self%t_Q_geo)) then
            call fields_get(self%imports, self%hi_Q_geo, self%bheatflx)
            self%bheatflx = -self%bheatflx                                     ! + = down
            self%has_bheatflx = .true.
        end if
    end subroutine boundary_from_imports

    logical function wired(self, h)
        class(cism_ice_t), intent(in) :: self
        integer,           intent(in) :: h
        wired = h > 0
        if (wired) wired = self%imports%f(h)%published
    end function wired

    logical function changed(self, h, t_seen)
        class(cism_ice_t), intent(in)    :: self
        integer,           intent(in)    :: h
        real(dp),          intent(inout) :: t_seen
        changed = wired(self, h)
        if (changed) changed = self%imports%f(h)%t1 /= t_seen
        if (changed) t_seen = self%imports%f(h)%t1
    end function changed

    ! =========================================================================
    ! Exports
    ! =========================================================================

    subroutine exports_static(self, t1)
        ! INSTANT, put once: the reference topography; footprint 1 everywhere (CISM can hold ice in
        ! every cell of its grid); the present day = the reference.
        class(cism_ice_t), intent(inout) :: self
        real(dp),          intent(in)    :: t1
        call fields_put(self%exports, self%h_z_bed_ref, self%z_bed_ref, t1=t1)
        call fields_put(self%exports, self%h_footprint, spread(spread(1.0_dp, 1, self%nx), 2, self%ny), t1=t1)
        call fields_put(self%exports, self%h_H_ice_pd,  self%H_ice_ref, t1=t1)
    end subroutine exports_static

    subroutine exports_geometry(self, t1)
        ! INSTANT: CISM's state, the bed and sea level unfolded, the mass.
        class(cism_ice_t), intent(inout) :: self
        real(dp),          intent(in)    :: t1

        real(dp), allocatable :: H(:,:), usrf(:,:), topg(:,:), f_g(:,:)
        real(dp) :: r

        allocate(H(self%nx, self%ny), usrf(self%nx, self%ny), topg(self%nx, self%ny), f_g(self%nx, self%ny))
        call cism_get_state(self%cism, thck=H, usrf=usrf, topg=topg, f_ground=f_g)
        r = self%cism%rhoo / self%cism%rhoi
        call fields_put(self%exports, self%h_H_ice,  H,             t1=t1)
        call fields_put(self%exports, self%h_z_srf,  usrf + self%z_sl, t1=t1)
        call fields_put(self%exports, self%h_z_bed,  topg + self%z_sl, t1=t1)
        call fields_put(self%exports, self%h_z_sl,   self%z_sl,     t1=t1)
        call fields_put(self%exports, self%h_f_ice,  merge(1.0_dp, 0.0_dp, H > 0.0_dp), t1=t1)
        call fields_put(self%exports, self%h_f_grnd, f_g,           t1=t1)
        call fields_put(self%exports, self%h_H_grnd, H - r*max(0.0_dp, -topg), t1=t1)
        call fields_put(self%exports, self%h_H_ice_ref, self%H_ice_ref, t1=t1)
        call fields_put(self%exports, self%h_M_ice, self%cism%rhoi*sum(H)*self%cism%dx*self%cism%dy*KG_TO_GT, t1=t1)
    end subroutine exports_geometry

    subroutine exports_rates(self, st)
        ! MEAN over [t0, t1]: CISM's mean rates of the last cism_run [m ice yr-1] in kg m-2 yr-1;
        ! cmb = -(calving + removal + lateral melt); mb_net = rhoi dHidt (the change of the mass).
        class(cism_ice_t), intent(inout) :: self
        type(step_time_t), intent(in)    :: st

        real(dp), allocatable :: dHdt(:,:), smb(:,:), bmb(:,:), calv(:,:), rem(:,:), lat(:,:)
        real(dp) :: rho

        allocate(dHdt(self%nx, self%ny))
        allocate(smb, bmb, calv, rem, lat, mold=dHdt)
        call cism_get_fluxes(self%cism, dthck_dt=dHdt, smb=smb, bmb=bmb, calving=calv, removal=rem, latmelt=lat)
        rho = self%cism%rhoi
        call fields_put(self%exports, self%h_dHidt,  dHdt,                    t1=st%t1, t0=st%t0)
        call fields_put(self%exports, self%h_smb,    rho*smb,                 t1=st%t1, t0=st%t0)
        call fields_put(self%exports, self%h_bmb,    -rho*bmb,                t1=st%t1, t0=st%t0)
        call fields_put(self%exports, self%h_cmb,    -rho*(calv + rem + lat), t1=st%t1, t0=st%t0)
        call fields_put(self%exports, self%h_mb_net, rho*dHdt,                t1=st%t1, t0=st%t0)
    end subroutine exports_rates

    ! =========================================================================
    ! Small helpers
    ! =========================================================================

    subroutine time_check(self, t, proc)
        class(cism_ice_t), intent(in) :: self
        real(dp),          intent(in) :: t
        character(len=*),  intent(in) :: proc
        if (abs(self%cism%time - t) > 1.0e-6_dp*max(1.0_dp, self%cism%tinc)) then
            call fesm_error(proc, "CISM's time is not the core's", "instance "//trim(self%name)//": CISM at "// &
                            to_str(self%cism%time)//" yr, the core at "//to_str(t)//" yr")
        end if
    end subroutine time_check

    function restart_file(self, dir) result(file)
        class(cism_ice_t), intent(in) :: self
        character(len=*),  intent(in) :: dir
        character(len=:), allocatable :: file
        file = trim(dir)//"/"//trim(self%name)//"_restart.nc"
    end function restart_file

    function base_name(path) result(b)
        character(len=*), intent(in)  :: path
        character(len=:), allocatable :: b
        integer :: k
        k = index(trim(path), "/", back=.true.)
        b = trim(path(k+1:))
    end function base_name

    function real_str(x) result(s)
        ! A real in full precision for CISM's config parser.
        real(dp), intent(in) :: x
        character(len=:), allocatable :: s
        character(len=32) :: w
        write(w, '(es24.16e3)') x
        s = trim(adjustl(w))
    end function real_str

end module kryos_ice_cism
