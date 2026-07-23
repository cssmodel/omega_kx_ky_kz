F90	= mpiifort 
#FFLAGS	= -O2 -assume byterecl -nofor-main -mcmodel=large -ftz -warn
#FFLAGS	= -O2 -assume byterecl -mcmodel=large -ftz -warn
#MUMPS_DIR    = /home/jkshin/lib/mumps/MUMPS_5.1.2/
#PARMETIS_DIR = /home/jkshin/lib/ParMetis4.0.3/parmetis-4.0.3/
#MKL_DIR	     = /opt/intel/compilers_and_libraries_2016.2.181/linux/mkl/lib/intel64_lin/


#F90 = /engrid/enhpc/mpich2-1.3.2-hydra-p1-no-opt/intel/v11.1.046/bin/mpif90
FFLAGS	= -O2 -assume byterecl -mcmodel=large -ftz -warn -qopenmp
MUMPS_DIR    = /home/jmkwon/Library/MUMPS_5.1.2
PARMETIS_DIR = /home/jmkwon/Library/ParMETIS-4.0.3
#MKL_DIR      = /usr/local/enhpc/intel/v11.1/064/mkl/lib/em64t
MKL_DIR      = /opt/intel/oneapi/mkl/latest/lib/intel64/

LIB_MODULES=-L$(MUMPS_DIR)/lib -lcmumps -lmumps_common -lpord		\
            -L$(PARMETIS_DIR)/lib -lparmetis -lmetis			\
            -L$(MKL_DIR) -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lmkl_blacs_intelmpi_lp64 -lmkl_lapack95_lp64 -lmkl_scalapack_lp64 \

INC_MODULES=-I$(MUMPS_DIR)/include	\
            -I$(PARMETIS_DIR)/include

TARGET  =3d_mkl_omega_kx_ky_kz.e 
OBJECTS =3d_mkl_omega_kx_ky_kz.o 
TARGET  =3d_full_fft.e 
OBJECTS =3d_full_fft.o	 
TARGET  =3d_inverse_full_fft.e 
OBJECTS =3d_inverse_full_fft.o	 
TARGET  =snap_syn_freq_time.e 
OBJECTS =snap_syn_freq_time.o	 
all:	$(OBJECTS) $(TARGET)

$(TARGET): $(OBJECTS)
	echo "Generating modeling"
	$(F90) $(FFLAGS) -o $(TARGET) $(OBJECTS)  $(LIB_MODULES)

make_dir:
	mkdir -p include

clean: 	
	rm -rf *.a *.o *.e include/

.SUFFIXES: .o .f90 

.f90.o:
	$(F90) $(FFLAGS) $(INC_MODULES) -c $<
#.f.o:
#	$(F90) $(FFLAGS) $(INC_MODULES) -c $<
