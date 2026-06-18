project(HRMFoam)

set(HRMFoam_SOURCES
  HRMFoam.C
  pressureTransmissiveFvPatchScalarField.C
  coolpropmodelcalc.h coolpropmodelcalc.cpp
)



set(OF_INCLUDE_DIRS
  OpenFOAM
  finiteVolume
  OSspecific/POSIX
  lduSolvers
  turbulenceModels
  transportModels
  turbulenceModels/incompressible/RAS/RASModel
  transportModels/incompressible/singlePhaseTransportModel
  thermophysicalModels/basic
  dynamicMesh/dynamicFvMesh
  dynamicMesh/dynamicMesh
  meshTools
)

set(OF_LIBS
)

set(INCLUDE_DIRS
)

add_compile_definitions(USE_COOLPROP)
set(OF_VERSIONS OFesi2112)
setup_exe_target_OF(HRMFoam "${HRMFoam_SOURCES}" "${OF_INCLUDE_DIRS}" "${OF_LIBS}" "" "libcoolprop" ""
) 
