include Makefile.inc
CODE = phonon_polariton
PROG = ../../build/$(CODE)/$(CODE)
OBJECT_PATH=../../build/$(CODE)/

OBJS = $(OBJECT_PATH)main.o\
 $(OBJECT_PATH)options.o\
 $(OBJECT_PATH)io.o\
 $(OBJECT_PATH)lineshape_helper.o\
 $(OBJECT_PATH)lo_polariton_dispersion_relations.o\
 $(OBJECT_PATH)lo_polariton_dispersion_relations_generate.o\
 $(OBJECT_PATH)lo_polariton_bandstructure_on_path.o\
 $(OBJECT_PATH)lo_polariton_hyperbolic.o\
 $(OBJECT_PATH)lo_polariton_selfenergy.o\
 $(OBJECT_PATH)lo_polariton_selfenergy_electric.o\
 $(OBJECT_PATH)lo_quasiparticle_matrix_elements.o\
 $(OBJECT_PATH)lo_quasiparticle_matrix_elements_polariton.o\
 $(OBJECT_PATH)lo_nbody_kinematics.o\
 $(OBJECT_PATH)polariton_selfenergy.o\
 $(OBJECT_PATH)polariton_selfenergy_threebody.o\
 $(OBJECT_PATH)spectralfunction_along_path.o\
 $(OBJECT_PATH)dielectric.o\
 $(OBJECT_PATH)dielectric_setup.o\
 $(OBJECT_PATH)dielectric_helper.o\
 $(OBJECT_PATH)lo_polariton_dos.o\
 $(OBJECT_PATH)lo_interpolate_polariton.o\
 $(OBJECT_PATH)lo_phonon_selfenergy.o\
 $(OBJECT_PATH)lo_phonon_selfenergy_gaussian.o\
 $(OBJECT_PATH)lo_phonon_selfenergy_tetrahedron.o\
 $(OBJECT_PATH)lo_phonon_selfenergy_fourthorder.o\
 $(OBJECT_PATH)lo_phonon_selfenergy_scatteringrates.o\

LPATH = -L../../lib $(blaslapackLPATH) $(incLPATHhdf) $(incLPATHmpi) $(incLPATHfft)
IPATH = -I../../inc/libolle -I../../inc/libflap $(blaslapackIPATH) ${incIPATHhdf} $(incIPATHmpi) $(incIPATHfft)
LIBS = -lolle -lflap $(blaslapackLIBS) ${incLIBShdf} $(incLIBSmpi) $(incLIBSfft)

OPT = -Ofast
#OPT = -O0 -fbacktrace -fcheck=all -finit-real=nan -finit-derived -fmax-errors=10 -Wall -fcheck=no-recursion
F90 = $(FC) $(LPATH) $(IPATH) $(MODULE_FLAG) $(OBJECT_PATH) #$(warnings_gcc)
F90FLAGS = $(OPT) $(MODS) $(LIBS)

all: $(PROG)

$(PROG): $(OBJS)
	$(F90) $(LDFLAGS) -o $@ $(OBJS) $(LIBS)

clean:
	rm -f $(PROG) $(OBJS) $(OBJECT_PATH)*.mod

$(OBJECT_PATH)main.o:\
	main.f90\
	../../lib/libolle.a\
	$(OBJECT_PATH)options.o\
	$(OBJECT_PATH)io.o\
	$(OBJECT_PATH)lineshape_helper.o\
	$(OBJECT_PATH)polariton_selfenergy.o\
	$(OBJECT_PATH)lo_polariton_hyperbolic.o\
	$(OBJECT_PATH)lo_polariton_dispersion_relations.o\
	$(OBJECT_PATH)lo_polariton_bandstructure_on_path.o\
	$(OBJECT_PATH)lo_polariton_selfenergy.o\
	$(OBJECT_PATH)lo_quasiparticle_matrix_elements.o\
	$(OBJECT_PATH)lo_nbody_kinematics.o\
	$(OBJECT_PATH)spectralfunction_along_path.o\
	$(OBJECT_PATH)dielectric.o\
	$(OBJECT_PATH)lo_polariton_dos.o\
	$(OBJECT_PATH)lo_interpolate_polariton.o\
	$(OBJECT_PATH)lo_phonon_selfenergy.o
	$(F90) $(F90FLAGS) -c main.f90 $(LIBS) -o $@
$(OBJECT_PATH)options.o:
	$(F90) $(F90FLAGS) -c options.f90 $(LIBS) -o $@
$(OBJECT_PATH)lineshape_helper.o:\
	lineshape_helper.f90
	$(F90) $(F90FLAGS) -c lineshape_helper.f90 $(LIBS) -o $@
$(OBJECT_PATH)io.o:\
	io.f90\
	$(OBJECT_PATH)polariton_selfenergy.o\
	$(OBJECT_PATH)dielectric.o\
	$(OBJECT_PATH)lineshape_helper.o
	$(F90) $(F90FLAGS) -c io.f90 $(LIBS) -o $@
$(OBJECT_PATH)lo_realspace_selfenergy.o:
	$(F90) $(F90FLAGS) -c lo_realspace_selfenergy.f90 $(LIBS) -o $@
$(OBJECT_PATH)lo_polariton_dispersion_relations.o:\
	lo_polariton_dispersion_relations.f90
	$(F90) $(F90FLAGS) -c lo_polariton_dispersion_relations.f90 $(LIBS) -o $@
$(OBJECT_PATH)lo_polariton_dispersion_relations_generate.o:\
	lo_polariton_dispersion_relations_generate.f90\
	$(OBJECT_PATH)lo_polariton_dispersion_relations.o
	$(F90) $(F90FLAGS) -c lo_polariton_dispersion_relations_generate.f90 $(LIBS) -o $@
$(OBJECT_PATH)lo_polariton_bandstructure_on_path.o:\
	lo_polariton_bandstructure_on_path.f90\
	$(OBJECT_PATH)lo_polariton_dispersion_relations.o
	$(F90) $(F90FLAGS) -c lo_polariton_bandstructure_on_path.f90 $(LIBS) -o $@

$(OBJECT_PATH)polariton_selfenergy.o:\
	polariton_selfenergy.f90\
	$(OBJECT_PATH)options.o\
	$(OBJECT_PATH)lineshape_helper.o\
	$(OBJECT_PATH)lo_quasiparticle_matrix_elements.o\
	$(OBJECT_PATH)lo_nbody_kinematics.o\
	$(OBJECT_PATH)lo_polariton_dispersion_relations.o
	$(F90) $(F90FLAGS) -c polariton_selfenergy.f90 $(LIBS) -o $@
$(OBJECT_PATH)polariton_selfenergy_threebody.o:\
	polariton_selfenergy_threebody.f90\
	$(OBJECT_PATH)polariton_selfenergy.o\
	$(OBJECT_PATH)lo_polariton_dispersion_relations.o
	$(F90) $(F90FLAGS) -c polariton_selfenergy_threebody.f90 $(LIBS) -o $@

$(OBJECT_PATH)lo_phonon_selfenergy.o:\
	lo_phonon_selfenergy.f90\
	$(OBJECT_PATH)options.o\
	$(OBJECT_PATH)lineshape_helper.o
	$(F90) $(F90FLAGS) -c lo_phonon_selfenergy.f90 $(LIBS) -o $@
$(OBJECT_PATH)lo_phonon_selfenergy_gaussian.o:\
	lo_phonon_selfenergy_gaussian.f90\
	$(OBJECT_PATH)lo_phonon_selfenergy.o
	$(F90) $(F90FLAGS) -c lo_phonon_selfenergy_gaussian.f90 $(LIBS) -o $@
$(OBJECT_PATH)lo_phonon_selfenergy_tetrahedron.o:\
	lo_phonon_selfenergy_tetrahedron.f90\
	$(OBJECT_PATH)lo_phonon_selfenergy.o
	$(F90) $(F90FLAGS) -c lo_phonon_selfenergy_tetrahedron.f90 $(LIBS) -o $@
$(OBJECT_PATH)lo_phonon_selfenergy_fourthorder.o:\
	lo_phonon_selfenergy_fourthorder.f90\
	$(OBJECT_PATH)lo_phonon_selfenergy.o
	$(F90) $(F90FLAGS) -c lo_phonon_selfenergy_fourthorder.f90 $(LIBS) -o $@
$(OBJECT_PATH)lo_phonon_selfenergy_scatteringrates.o:\
	lo_phonon_selfenergy_scatteringrates.f90\
	$(OBJECT_PATH)lo_phonon_selfenergy.o
	$(F90) $(F90FLAGS) -c lo_phonon_selfenergy_scatteringrates.f90 $(LIBS) -o $@

$(OBJECT_PATH)lo_polariton_selfenergy.o:\
	lo_polariton_selfenergy.f90\
	$(OBJECT_PATH)options.o\
	$(OBJECT_PATH)lineshape_helper.o\
	$(OBJECT_PATH)lo_quasiparticle_matrix_elements.o\
	$(OBJECT_PATH)lo_nbody_kinematics.o\
	$(OBJECT_PATH)lo_polariton_dispersion_relations.o
	$(F90) $(F90FLAGS) -c lo_polariton_selfenergy.f90 $(LIBS) -o $@
$(OBJECT_PATH)lo_polariton_selfenergy_electric.o:\
	lo_polariton_selfenergy_electric.f90\
	$(OBJECT_PATH)lo_polariton_selfenergy.o
	$(F90) $(F90FLAGS) -c lo_polariton_selfenergy_electric.f90 $(LIBS) -o $@

$(OBJECT_PATH)lo_quasiparticle_matrix_elements.o:\
	lo_quasiparticle_matrix_elements.f90\
	$(OBJECT_PATH)lo_polariton_dispersion_relations.o
	$(F90) $(F90FLAGS) -c lo_quasiparticle_matrix_elements.f90 $(LIBS) -o $@
$(OBJECT_PATH)lo_quasiparticle_matrix_elements_polariton.o:\
	lo_quasiparticle_matrix_elements_polariton.f90\
	$(OBJECT_PATH)lo_quasiparticle_matrix_elements.o
	$(F90) $(F90FLAGS) -c lo_quasiparticle_matrix_elements_polariton.f90 $(LIBS) -o $@

$(OBJECT_PATH)lo_nbody_kinematics.o:\
	lo_nbody_kinematics.f90\
	$(OBJECT_PATH)options.o\
	$(OBJECT_PATH)lineshape_helper.o\
	$(OBJECT_PATH)lo_quasiparticle_matrix_elements.o\
	$(OBJECT_PATH)lo_polariton_dispersion_relations.o
	$(F90) $(F90FLAGS) -c lo_nbody_kinematics.f90 $(LIBS) -o $@

$(OBJECT_PATH)spectralfunction_along_path.o:\
	spectralfunction_along_path.f90\
	$(OBJECT_PATH)options.o\
	$(OBJECT_PATH)lineshape_helper.o\
	$(OBJECT_PATH)lo_quasiparticle_matrix_elements.o\
	$(OBJECT_PATH)polariton_selfenergy.o\
	$(OBJECT_PATH)lo_polariton_dispersion_relations.o\
	$(OBJECT_PATH)dielectric.o
	$(F90) $(F90FLAGS) -c spectralfunction_along_path.f90 $(LIBS) -o $@

$(OBJECT_PATH)dielectric.o:\
	dielectric.f90\
	$(OBJECT_PATH)options.o\
	$(OBJECT_PATH)lineshape_helper.o\
	$(OBJECT_PATH)polariton_selfenergy.o
	$(F90) $(F90FLAGS) -c dielectric.f90 $(LIBS) -o $@
$(OBJECT_PATH)dielectric_setup.o:\
	dielectric_setup.f90\
	$(OBJECT_PATH)dielectric.o
	$(F90) $(F90FLAGS) -c dielectric_setup.f90 $(LIBS) -o $@
$(OBJECT_PATH)dielectric_helper.o:\
	dielectric_helper.f90\
	$(OBJECT_PATH)dielectric.o
	$(F90) $(F90FLAGS) -c dielectric_helper.f90 $(LIBS) -o $@
$(OBJECT_PATH)lo_polariton_dos.o:\
	lo_polariton_dos.f90\
	$(OBJECT_PATH)polariton_selfenergy.o
	$(F90) $(F90FLAGS) -c lo_polariton_dos.f90 $(LIBS) -o $@

$(OBJECT_PATH)lo_polariton_hyperbolic.o:\
	lo_polariton_hyperbolic.f90\
	$(OBJECT_PATH)options.o\
	$(OBJECT_PATH)lineshape_helper.o\
	$(OBJECT_PATH)lo_quasiparticle_matrix_elements.o\
	$(OBJECT_PATH)polariton_selfenergy.o\
	$(OBJECT_PATH)lo_polariton_dispersion_relations.o\
	$(OBJECT_PATH)dielectric.o
	$(F90) $(F90FLAGS) -c lo_polariton_hyperbolic.f90 $(LIBS) -o $@

$(OBJECT_PATH)lo_interpolate_polariton.o:\
	lo_interpolate_polariton.f90\
	$(OBJECT_PATH)lo_phonon_selfenergy.o\
	$(OBJECT_PATH)lo_polariton_selfenergy.o\
	$(OBJECT_PATH)lo_polariton_dispersion_relations.o\
	$(OBJECT_PATH)lo_polariton_bandstructure_on_path.o
	$(F90) $(F90FLAGS) -c lo_interpolate_polariton.f90 $(LIBS) -o $@
