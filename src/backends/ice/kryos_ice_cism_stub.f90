module kryos_ice_cism
    ! Stub of the CISM ice backend, compiled when kryos is built with cism=0: same module and type
    ! as kryos_ice_cism.f90, no CISM library. Its constraints are unlinked, so the factory stops with
    ! the rebuild hint.

    use precision,       only: dp
    use fesm_log,        only: fesm_error
    use kryos_component, only: init_ctx_t, step_time_t, constraints_t
    use kryos_ice,       only: ice_t

    implicit none

    private
    public :: cism_ice_t, cism_ice_constraints

    type, extends(ice_t) :: cism_ice_t
    contains
        procedure :: init          => cism_init_
        procedure :: update        => cism_update_
        procedure :: restart_write => cism_restart_write_
        procedure :: restart_read  => cism_restart_read_
    end type cism_ice_t

contains

    function cism_ice_constraints() result(con)
        type(constraints_t) :: con
        con = constraints_t(linked=.false., build_flag="cism=1")
    end function cism_ice_constraints

    subroutine unavailable(self)               ! safety net: backend_admit stops first
        class(cism_ice_t), intent(in) :: self
        call fesm_error("kryos_ice_cism", "instance `"//trim(self%name)// &
                        "` needs backend `cism`: rebuild kryos with `cism=1`")
    end subroutine unavailable

    subroutine cism_init_(self, ctx)
        class(cism_ice_t), intent(inout) :: self
        type(init_ctx_t),     intent(in)    :: ctx
        associate (unused => ctx%time); end associate
        call unavailable(self)
    end subroutine cism_init_

    subroutine cism_update_(self, st)
        class(cism_ice_t), intent(inout) :: self
        type(step_time_t),    intent(in)    :: st
        associate (unused => st%t1); end associate
        call unavailable(self)
    end subroutine cism_update_

    subroutine cism_restart_write_(self, dir, t)
        class(cism_ice_t), intent(inout) :: self
        character(len=*),     intent(in)    :: dir
        real(dp),             intent(in)    :: t
        associate (unused => len(dir) + t); end associate
        call unavailable(self)
    end subroutine cism_restart_write_

    subroutine cism_restart_read_(self, dir, t)
        class(cism_ice_t), intent(inout) :: self
        character(len=*),     intent(in)    :: dir
        real(dp),             intent(in)    :: t
        associate (unused => len(dir) + t); end associate
        call unavailable(self)
    end subroutine cism_restart_read_

end module kryos_ice_cism
