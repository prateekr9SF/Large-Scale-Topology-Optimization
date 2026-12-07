
.PHONY: all clean install uninstall

# CalTop with PARDISO and the PETSc BDDC solver (CALTOP_SOLVER=bddc).
# Edit the paths below. PETSc must be built against the same MKL as MKL_LIB.

# Define paths for ARPACK and PETSc
ARPACK_PATH = <ARPACK installation_dir>
PETSC_DIR   = <PETSc installation_dir>
PETSC_ARCH  = <PETSc arch, printed at the end of PETSc's configure>

# PETSc's compiler and library settings (PETSC_CC_INCLUDES, PETSC_WITH_EXTERNAL_LIB)
include $(PETSC_DIR)/$(PETSC_ARCH)/lib/petsc/conf/petscvariables

#Directories
SRC_DIR = src
OBJ_DIR = obj
INCLUDE_DIR = include
BIN_DIR = bin

# Installation Prefix (Default: Current Directory)
PREFIX ?= $(shell pwd)
BINDIR = $(PREFIX)/bin

# Compiler and flags
CFLAGS = -Wall $(OPT) -fopenmp -DARCH="Linux" -DARPACK -DPARDISO -DMATRIXSTORAGE -DUSE_MT=1 -DMKL_LP64 -I$(MKL_INCLUDE) -I$(INCLUDE_DIR) \
         -DCALTOP_BDDC $(PETSC_CC_INCLUDES)

FFLAGS = -Wall -O3 -fallow-argument-mismatch

# MPI compiler wrappers (the ones PETSc was configured with)
CC = mpicc
FC = mpif90

#INTEL MKL
MKL_LIB= <oneAPI_installation_path/intel/oneapi/mkl/year/lib/intel64>
MKL_INCLUDE=<oneAPI_installation_path/intel/oneapi/mkl/year/include>

CMPLR_PATH=/opt/intel/oneapi/compiler/2025.1/bin

# Defauilt target
all: $(BIN_DIR)/calTop.exe

# Ensure object directory exists
$(OBJ_DIR) $(BIN_DIR):
	mkdir -p $@

# Include additional makefile if necessary
include Makefile.inc

# Source files and objects
SCCXMAIN = $(SRC_DIR)/ccx_2.15.c

OCCXF = $(SCCXF:$(SRC_DIR)/%.f=$(OBJ_DIR)/%.o)
OCCXC = $(SCCXC:$(SRC_DIR)/%.c=$(OBJ_DIR)/%.o)
OCCXMAIN = $(OBJ_DIR)/ccx_2.15.o

# Libraries: MKL comes with PETSc (PETSC_WITH_EXTERNAL_LIB), so there is a
# single BLAS/LAPACK. --exclude-libs keeps MUMPS and PETSc on MKL instead of
# the reference BLAS/LAPACK routines compiled into ccx_2.15.a.
LIBS = \
	$(ARPACK_PATH)/libarpack_INTEL.a \
	-Wl,--exclude-libs,ALL $(PETSC_WITH_EXTERNAL_LIB) \
	-lpthread -lm -ldl

# Object file compilation rules
$(OBJ_DIR)/%.o: $(SRC_DIR)/%.c | $(OBJ_DIR)
	$(CC) $(CFLAGS) -I$(MKL_INCLUDE) -c $< -o $@

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.f | $(OBJ_DIR)
	$(FC) $(FFLAGS) -c $< -o $@

# Build executable in bin/
$(BIN_DIR)/calTop.exe: $(OCCXMAIN) ccx_2.15.a | $(BIN_DIR) $(OBJ_DIR)
	./date.pl
	$(CC) $(CFLAGS) -c $(SRC_DIR)/ccx_2.15.c -o $(OBJ_DIR)/ccx_2.15.o
	$(FC) -Wall -O3 -fopenmp -o $@ $(OCCXMAIN) ccx_2.15.a $(LIBS)
	@echo "Build successful!"

# Build static library
ccx_2.15.a: $(OCCXF) $(OCCXC) | $(OBJ_DIR)
	ar vr $@ $^

# Install target (default: install in current directory)
install: $(BIN_DIR)/calTop.exe
	@echo "Installing calTop.exe to $(BINDIR)"
	mkdir -p $(BINDIR)
	cp $(BIN_DIR)/calTop.exe $(BINDIR)/
	chmod +x $(BINDIR)/calTop.exe

# Uninstall target
uninstall:
	@echo "Removing calTop.exe from $(BINDIR)"
	rm -f $(BINDIR)/calTop.exe

clean:
	rm -f $(OBJ_DIR)/*.o $(BIN_DIR)/*.* ccx_2.15.a