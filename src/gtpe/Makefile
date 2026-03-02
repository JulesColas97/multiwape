# make : compilatioi
# make omp : compilation avec -fopenmp
# possibilite de decommenter lignes pour ajouter d'autres options de compilation a FCFLAGS

SHELL = /bin/bash

chemin_modules = './'
chemin_interpo = '../interpolation/'

FC = gfortran
IFC = ifort

LIB = /usr/lib/x86_64-linux-gnu/hdf5/serial
INC = /usr/include/hdf5/serial

LIBI =$(HDF5)/lib
INCI = $(HDF5)/include
INCN = /usr/lib64/gfortran/modules

# Warnings flags
#FCFLAGS = -Waliasing
#FCFLAGS += -Wampersand
#FCFLAGS += -Wconversion
#FCFLAGS += -Wsurprising
#FCFLAGS += -Wc-binding-type
#FCFLAGS += -Wintrinsics-std
#FCFLAGS += -Wtabs -Wall
#FCFLAGS += -Wintrinsic-shadow
#FCFLAGS += -Wline-truncation
#FCFLAGS += -Wtarget-lifetime
#FCFLAGS += -Wreal-q-constant
#FCFLAGS += std=f2003
#FCFLAGS += -fimplicit-none

FCFLAGS += -fcheck=all -fbacktrace
FCFLAGS += -O3 -fdefault-real-8  #-finit-real=nan

IFCFLAGS += -O3 -traceback -g -r8  -fpe0  -mcmodel=medium -shared-intel
# IFCFLAGS += -p -r8 -g -O3 -fpe-all=0 -traceback -ftrapuv -fp-stack-check -check all -check bounds -debug all -mcmodel=medium -shared-intel
#IFCFLAGS += -ipo


EXE = GTPE
SRC = PE_2D_GTPE.f90

#all: compil simu

#omp : FCFLAGS += -fopenmp
omp : compil

compil :
	#Compilation des modules, l'ordre est important
	$(FC) -c $(FCFLAGS) $(chemin_modules)/types.f90
	$(FC) -c $(FCFLAGS) $(chemin_interpo)/bspline_kinds_module.f90
	$(FC) -c $(FCFLAGS) $(chemin_interpo)/bspline_sub_module.f90
	$(FC) -c $(FCFLAGS) $(chemin_interpo)/interpo.f90
	$(FC) -I/$(INC) -c $(FCFLAGS) $(chemin_modules)/utils.f90
	$(FC) -I/$(INC) -c $(FCFLAGS) $(chemin_modules)/read_write.f90
	$(FC) -I/$(INC) -c $(FCFLAGS) $(chemin_modules)/init.f90
	$(FC) -I/$(INC) -c $(FCFLAGS) $(chemin_modules)/gtpe.f90
	$(FC) -I/$(INC) -c $(FCFLAGS) $(SRC)

	#Compilation du programme
	# -I donne un repertoire ou chercher les .mod
#	$(FC) $(SRC)  -I$(chemin_dossier_src_comp) $(chemin_dossier_src_comp)/*.o -o  $(EXE) $(FCFLAGS)
	$(FC) $(FCFLAGS) -L/$(LIB) ./*.o -o $(EXE) -lhdf5 -lhdf5_fortran

newton :

	$(FC) -c $(FCFLAGS) $(chemin_modules)/types.f90
	$(FC) -c $(FCFLAGS) $(chemin_interpo)/bspline_kinds_module.f90
	$(FC) -c $(FCFLAGS) $(chemin_interpo)/bspline_sub_module.f90
	$(FC) -c $(FCFLAGS) $(chemin_interpo)/interpo.f90
	$(FC) -I/$(INCN) -c $(FCFLAGS) $(chemin_modules)/utils.f90
	$(FC) -I/$(INCN) -c $(FCFLAGS) $(chemin_modules)/read_write.f90
	$(FC) -I/$(INCN) -c $(FCFLAGS) $(chemin_modules)/init.f90
	$(FC) -I/$(INCN) -c $(FCFLAGS) $(chemin_modules)/wape.f90
	$(FC) -I/$(INCN) -c $(FCFLAGS) $(SRC)

        #Compilation du programme
        # -I donne un repertoire ou chercher les .mod
        #  #       $(FC) $(SRC)  -I$(chemin_dossier_src_comp) $(chemin_dossier_src_comp)/*.o -o  $(EXE) $(FCFLAGS)
	$(FC) $(FCFLAGS) -L/$(INCN) ./*.o -o $(EXE) -lhdf5 -lhdf5_fortran

intel :
	$(IFC) -c $(IFCFLAGS) $(chemin_modules)/types.f90
	$(IFC) -c $(IFCFLAGS) $(chemin_interpo)/bspline_kinds_module.f90
	$(IFC) -c $(IFCFLAGS) $(chemin_interpo)/bspline_sub_module.f90
	$(IFC) -c $(IFCFLAGS) $(chemin_interpo)/interpo.f90
	$(IFC)  -c $(IFCFLAGS) -I$(INC) $(chemin_modules)/utils.f90
	$(IFC)  -c $(IFCFLAGS) -I$(INC) $(chemin_modules)/read_write.f90
	$(IFC)  -c $(IFCFLAGS) -I$(INC) $(chemin_modules)/init.f90
	$(IFC)  -c $(IFCFLAGS) -I$(INC) $(chemin_modules)/gtpe.f90
	$(IFC)  -c $(IFCFLAGS) -I$(INC) $(SRC)
	$(IFC) $(IFCFLAGS) -L$(LIB) ./*.o -o $(EXE) -lhdf5 -lhdf5_fortran


clean :

	rm *.o
	rm *.mod
	rm PE_2D_WAPE



