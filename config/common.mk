# Shared build configuration for kryos (dependency wiring).
#
# Loaded *after* the compiler and machine fragments (configme assembles them in
# the order: compiler -> machine -> netCDF -> common). This file references
# variables those provide: FFLAGS / FFLAGS_OPENMP (compiler) and LIB_NC
# (machine or auto-detected netCDF). It defines variables only; the rules that
# use them are in config/Makefile.
#
# Every dependency is a sibling checkout (or symlink) at the repo root, as in
# yelmox: fesm-utils, yelmo, FastIsostasy, chion, insol, ...

# Floating point: kryos checks conservation to round-off (test_globe_ice, test_wiring) and must keep IEEE
# semantics, while the machine fragments optimise with -Ofast (dkrz_levante). The value-safe flag of the compiler is
# appended (the last one wins), as in PlasticIceSheet.
FPSAFE_ifx      = -fp-model precise
FPSAFE_ifort    = -fp-model precise
FPSAFE_gfortran = -fno-fast-math
DFLAGS_NODEBUG += $(FPSAFE_$(COMPILER))

# fesm-utils: the only mandatory dependency (serial build by default here;
# swapped to the OpenMP variant below).
FESMUTILSROOT = fesm-utils
FESMUTILSLIBDIR = ${FESMUTILSROOT}/include-serial

# fesm-utils' external libraries, needed on the link line by yelmo (LIS) and by
# FastHydrology/FastIsostasy (FFTW).
LISROOT  = ${FESMUTILSROOT}/lis/lis-serial
FFTWROOT = ${FESMUTILSROOT}/fftw/fftw-serial
LIB_FFTW_LIBS = -lfftw3 -lm

# OpenMP build (make openmp=1): swap the serial dependency builds for their
# OpenMP variants and append the compiler's OpenMP flag (FFLAGS_OPENMP, set in
# the compiler fragment). The host must link the variant matching its build.
ifeq ($(openmp), 1)
    FESMUTILSLIBDIR = ${FESMUTILSROOT}/include-omp
    LISROOT  = ${FESMUTILSROOT}/lis/lis-omp
    FFTWROOT = ${FESMUTILSROOT}/fftw/fftw-omp
    LIB_FFTW_LIBS = -lfftw3_omp -lfftw3 -lm

    FFLAGS += $(FFLAGS_OPENMP)
endif

# Position-independent code (make pic=1): needed to link the objects into a
# shared library (a future C API); the static deps must be built with pic=1 too.
ifeq ($(pic), 1)
    FFLAGS += -fPIC
endif

INC_FESMUTILS = -I${FESMUTILSLIBDIR}
LIB_FESMUTILS = -L${FESMUTILSLIBDIR} -lfesmutils
FESMUTILS_ARCHIVE = $(FESMUTILSLIBDIR)/libfesmutils.a

INC_LIS = -I${LISROOT}/include
LIB_LIS = -L${LISROOT}/lib -llis
LIS_ARCHIVE = $(LISROOT)/lib/liblis.a

INC_FFTW = -I${FFTWROOT}/include
LIB_FFTW = -L${FFTWROOT}/lib $(LIB_FFTW_LIBS)
FFTW_ARCHIVE = $(FFTWROOT)/lib/libfftw3.a

# Backend library roots (used only when the backend is switched on below).
YELMOROOT = yelmo
INC_YELMO = -I${YELMOROOT}/libyelmo/include
LIB_YELMO = -L${YELMOROOT}/libyelmo/include -lyelmo
YELMO_ARCHIVE = $(YELMOROOT)/libyelmo/include/libyelmo.a

# yelmo's own dependencies: its static archive does not pull them in
# transitively, so the link line names them (as in yelmox).
LIB_FASTHYDRO = -L${YELMOROOT}/FastHydrology/include -lfasthydro
LIB_ELSA      = -L${YELMOROOT}/elsa/libelsa/include -lelsa
LIB_TRACER    = -L${YELMOROOT}/tracer/libtracer/include -ltracer

ISOSTASYROOT = FastIsostasy
INC_ISOSTASY = -I${ISOSTASYROOT}/libisostasy/include
LIB_ISOSTASY = -L${ISOSTASYROOT}/libisostasy/include -lisostasy
ISOSTASY_ARCHIVE = $(ISOSTASYROOT)/libisostasy/include/libisostasy.a

CHIONROOT = chion
INC_CHION = -I${CHIONROOT}/libchion/include
LIB_CHION = -L${CHIONROOT}/libchion/include -lchion
CHION_ARCHIVE = $(CHIONROOT)/libchion/include/libchion.a

# insol: serial, no dependencies; always linked (the forcing resolves the orbit, kryos_orbit).
INSOLROOT = insol
INC_INSOL = -I${INSOLROOT}/libinsol/include
LIB_INSOL = -L${INSOLROOT}/libinsol/include -linsol
INSOL_ARCHIVE = $(INSOLROOT)/libinsol/include/libinsol.a

# The roots of the input/ copies (input/sync.txt), for make sync-input and the
# staleness check of make check.
input_roots = FESMUTILSROOT=$(FESMUTILSROOT) YELMOROOT=$(YELMOROOT) CHIONROOT=$(CHIONROOT) \
              INSOLROOT=$(INSOLROOT) VILMAROOT=$(VILMAROOT)

REMBOROOT = rembo1
INC_REMBO = -I${REMBOROOT}/librembo/include
LIB_REMBO = -L${REMBOROOT}/librembo/include -lrembo
REMBO_ARCHIVE = $(REMBOROOT)/librembo/include/librembo.a

# VILMA2 (geo = vilma2): libvilma, and the SHTns that fesm-utils builds (make
# shtns, once; the serial or OpenMP variant as for LIS and FFTW). VILMA2 must be
# built with the same openmp= as kryos and fesm-utils.
VILMAROOT = vilma2
INC_VILMA = -I${VILMAROOT}/libvilma/include
LIB_VILMA = -L${VILMAROOT}/libvilma/include -lvilma
VILMA_ARCHIVE = $(VILMAROOT)/libvilma/include/libvilma.a

# PlasticIceSheet (ice = plastic): the Fortran library libplastic.a (module plastic_ice, dp), a
# sibling checkout or symlink `PlasticIceSheet`, configured by configme. Built with the same openmp= as
# kryos and with lis=1 against the LIS of kryos' fesm-utils (its steady SMB-driven solve; config/Makefile).
PLASTICROOT = PlasticIceSheet
INC_PLASTIC = -I${PLASTICROOT}/libplastic/include
LIB_PLASTIC = -L${PLASTICROOT}/libplastic/include -lplastic ${LIB_LIS}
PLASTIC_ARCHIVE = $(PLASTICROOT)/libplastic/include/libplastic.a

# CISM (ice = cism): the Glissade dycore through its host interface cism_api (CISM fork
# alex-robinson/CISM, branch kryos-api), a sibling checkout or symlink `cism`, built with CMake
# by its own script (cism/builds/<machine>/<machine>-cmake.sh; docs/backend-cism.md), not by make.
# CISM is an MPI code: kryos links the MPI libraries of CISM's wrapper (CISM_MPILIBS: OpenMPI's
# --showme:link, else Intel MPI's -show without the compiler) and the BLAS that CISM's SLAP solvers
# call (CISM_BLAS); build in CISM's environment
# (source cism/builds/<machine>/<machine>-modules) and start kryos.x with srun -n 1.
CISMROOT   = cism
CISM_BUILD ?= $(CISMROOT)/builds/levante-intel
CISM_MPIFC ?= mpif90
CISM_MPILIBS ?= $(shell $(CISM_MPIFC) --showme:link 2> /dev/null || $(CISM_MPIFC) -show 2> /dev/null | cut -d' ' -f2-)
CISM_BLAS  ?= -qmkl=sequential -Wl,-rpath,$(MKLROOT)/lib/intel64
INC_CISM = -I$(CISM_BUILD)/fortran_mod_files
CISM_ARCHIVE = $(CISM_BUILD)/lib/libglimmercismfortran.a

# PaleoEmu (climate = paleoemu): the Fortran module paleoemu (fortran/ of
# the PaleoEmu repository, a sibling checkout or symlink `PaleoEmu`),
# libpaleoemu.a with paleoemu.mod. Serial, uses ncio of fesm-utils: build it
# with the compiler and the fesm-utils of kryos (make kryos builds it, as the other dependencies).
PALEOEMUROOT = PaleoEmu
INC_PALEOEMU = -I${PALEOEMUROOT}/fortran/build
LIB_PALEOEMU = -L${PALEOEMUROOT}/fortran/build -lpaleoemu
PALEOEMU_ARCHIVE = $(PALEOEMUROOT)/fortran/build/libpaleoemu.a

SHTNS_NAME = shtns
SHTNS_DIR  = shtns-serial
ifeq ($(openmp), 1)
    SHTNS_NAME = shtns_omp
    SHTNS_DIR  = shtns-omp
endif
LIB_SHTNS     = -L${FESMUTILSROOT}/SHTns/$(SHTNS_DIR)/lib -l$(SHTNS_NAME)
SHTNS_ARCHIVE = ${FESMUTILSROOT}/SHTns/$(SHTNS_DIR)/lib/lib$(SHTNS_NAME).a

# Backend switches (design section 9). Every backend library is optional: on,
# its INC/LIB/archive are added and its adapters are compiled; off, each
# adapter module is provided by its same-interface stub
# (src/backends/<component>/kryos_<component>_<backend>_stub.f90), whose init
# stops with "rebuild with <backend>=1". The adapter is selected by setting
# <module>_obj, which config/deps.mk requires for every module defined twice.
yelmo        ?= 1
fastisostasy ?= 1
chion        ?= 1
cism         ?= 0
pism         ?= 0
vilma        ?= 0
plastic      ?= 0
paleoemu     ?= 0
rembo        ?= 0

# The switch settings, recorded in the object-dir stamp (config/Makefile).
backend_config = yelmo$(yelmo)-fastisostasy$(fastisostasy)-chion$(chion)-cism$(cism)-pism$(pism)-vilma$(vilma)-plastic$(plastic)-paleoemu$(paleoemu)-rembo$(rembo)

INC_BACKENDS   =
LIB_BACKENDS   =
dep_archives   = $(FESMUTILS_ARCHIVE)
backend_roots  =
test_skip      =
need_lis_fftw  = 0

# The libraries whose version the build records (kryos_build_info, for the
# restart manifest): <name>:<root>, named as the build switch.
build_info_libs = fesm-utils:$(FESMUTILSROOT)

ifeq ($(yelmo), 1)
    kryos_ice_yelmo_obj = $(objdir)/kryos_ice_yelmo.o
    kryos_exp_relax_obj = $(objdir)/kryos_exp_relax.o
    kryos_exp_opt_cb_ref_obj = $(objdir)/kryos_exp_opt_cb_ref.o
    kryos_exp_opt_tf_obj = $(objdir)/kryos_exp_opt_tf.o
    kryos_exp_recon_obj = $(objdir)/kryos_exp_recon.o
    INC_BACKENDS   += $(INC_YELMO)
    LIB_BACKENDS   += $(LIB_YELMO) $(LIB_FASTHYDRO) $(LIB_ELSA) $(LIB_TRACER)
    dep_archives   += $(YELMO_ARCHIVE)
    backend_roots  += $(YELMOROOT)
    build_info_libs += yelmo:$(YELMOROOT)
    need_lis_fftw   = 1
else
    kryos_ice_yelmo_obj = $(objdir)/kryos_ice_yelmo_stub.o
    kryos_exp_relax_obj = $(objdir)/kryos_exp_relax_stub.o
    kryos_exp_opt_cb_ref_obj = $(objdir)/kryos_exp_opt_cb_ref_stub.o
    kryos_exp_opt_tf_obj = $(objdir)/kryos_exp_opt_tf_stub.o
    kryos_exp_recon_obj = $(objdir)/kryos_exp_recon_stub.o
    test_skip += $(testdir)/test_run_sequence.f90 $(testdir)/test_exp_opt_tf.f90
endif

ifeq ($(fastisostasy), 1)
    kryos_geo_fastisostasy_obj = $(objdir)/kryos_geo_fastisostasy.o
    INC_BACKENDS   += $(INC_ISOSTASY)
    LIB_BACKENDS   += $(LIB_ISOSTASY)
    dep_archives   += $(ISOSTASY_ARCHIVE)
    backend_roots  += $(ISOSTASYROOT)
    build_info_libs += fastisostasy:$(ISOSTASYROOT)
    need_lis_fftw   = 1
else
    kryos_geo_fastisostasy_obj = $(objdir)/kryos_geo_fastisostasy_stub.o
    test_skip += $(testdir)/test_geo_fastisostasy.f90 $(testdir)/test_globe.f90 $(testdir)/test_run_sequence.f90
endif

ifeq ($(chion), 1)
    kryos_surface_chion_obj = $(objdir)/kryos_surface_chion.o
    INC_BACKENDS   += $(INC_CHION)
    LIB_BACKENDS   += $(LIB_CHION)
    dep_archives   += $(CHION_ARCHIVE)
    backend_roots  += $(CHIONROOT)
    build_info_libs += chion:$(CHIONROOT)
else
    kryos_surface_chion_obj = $(objdir)/kryos_surface_chion_stub.o
    test_skip += $(testdir)/test_run_sequence.f90
endif

# insol: a dependency of the core (the forcing's orbit), not a switch
INC_BACKENDS   += $(INC_INSOL)
LIB_BACKENDS   += $(LIB_INSOL)
dep_archives   += $(INSOL_ARCHIVE)
backend_roots  += $(INSOLROOT)
build_info_libs += insol:$(INSOLROOT)

ifeq ($(vilma), 1)
    kryos_geo_vilma2_obj = $(objdir)/kryos_geo_vilma2.o
    INC_BACKENDS   += $(INC_VILMA)
    LIB_BACKENDS   += $(LIB_VILMA)
    dep_archives   += $(VILMA_ARCHIVE) $(SHTNS_ARCHIVE)
    backend_roots  += $(VILMAROOT)
    build_info_libs += vilma:$(VILMAROOT)
    need_lis_fftw   = 1
    LIB_SHTNS_USED  = $(LIB_SHTNS)
    test_skip += $(testdir)/test_geo_vilma2_stub.f90
else
    kryos_geo_vilma2_obj = $(objdir)/kryos_geo_vilma2_stub.o
    test_skip += $(testdir)/test_geo_vilma2.f90 $(testdir)/test_gia_sequence.f90
endif

ifeq ($(plastic), 1)
    kryos_ice_plastic_obj = $(objdir)/kryos_ice_plastic.o
    INC_BACKENDS   += $(INC_PLASTIC)
    LIB_BACKENDS   += $(LIB_PLASTIC)
    dep_archives   += $(PLASTIC_ARCHIVE)
    backend_roots  += $(PLASTICROOT)
    build_info_libs += plastic:$(PLASTICROOT)
else
    kryos_ice_plastic_obj = $(objdir)/kryos_ice_plastic_stub.o
    test_skip += $(testdir)/test_ice_plastic.f90
endif

ifeq ($(cism), 1)
    kryos_ice_cism_obj = $(objdir)/kryos_ice_cism.o
    INC_BACKENDS   += $(INC_CISM)
    LIB_BACKENDS   += $(CISM_ARCHIVE) $(CISM_MPILIBS) $(CISM_BLAS)
    dep_archives   += $(CISM_ARCHIVE)
    backend_roots  += $(CISMROOT)
    build_info_libs += cism:$(CISMROOT)
else
    kryos_ice_cism_obj = $(objdir)/kryos_ice_cism_stub.o
endif

ifeq ($(paleoemu), 1)
    kryos_climate_paleoemu_obj = $(objdir)/kryos_climate_paleoemu.o
    INC_BACKENDS   += $(INC_PALEOEMU)
    LIB_BACKENDS   += $(LIB_PALEOEMU)
    dep_archives   += $(PALEOEMU_ARCHIVE)
    backend_roots  += $(PALEOEMUROOT)
    build_info_libs += paleoemu:$(PALEOEMUROOT)
    test_skip += $(testdir)/test_climate_paleoemu_stub.f90
else
    kryos_climate_paleoemu_obj = $(objdir)/kryos_climate_paleoemu_stub.o
    test_skip += $(testdir)/test_climate_paleoemu.f90
endif

# Backends whose adapters arrive in later phases (design section 14).
ifeq ($(rembo), 1)
    $(error rembo=1: the climate/rembo adapter does not exist yet (phase 2))
endif
ifeq ($(pism), 1)
    $(error pism=1: the ice/pism adapter does not exist yet (phase 5))
endif

# fesm-utils' LIS and FFTW, when a backend needs them.
LIB_EXTERNAL =
LIB_SHTNS_USED ?=
ifeq ($(need_lis_fftw), 1)
    LIB_EXTERNAL  = $(LIB_LIS) $(LIB_SHTNS_USED) $(LIB_FFTW)
    dep_archives += $(LIS_ARCHIVE) $(FFTW_ARCHIVE)
endif

# Phase 3 WP1: the two-domain test needs what the sequence test needs; so does the VILMA2 sequence test (phase 4 WP4).
ifneq ($(findstring test_run_sequence.f90,$(test_skip)),)
    test_skip += $(testdir)/test_run_domains.f90 $(testdir)/test_gia_sequence.f90
endif

# Extra link flags. -Wl,-zmuldefs works around duplicate symbols in the static
# deps (the default on Linux). A machine fragment can disable it by setting
# `LFLAGS_EXTRA =` (macOS ld rejects -zmuldefs, so the macbook fragment does).
LFLAGS_EXTRA ?= -Wl,-zmuldefs

# Backend libraries before fesm-utils, which they all use; netCDF and the
# external libraries last.
LFLAGS = $(LIB_BACKENDS) $(LIB_FESMUTILS) $(LIB_NC) $(LIB_EXTERNAL) $(LFLAGS_EXTRA)
