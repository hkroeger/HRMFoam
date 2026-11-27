project(HRMFoam)

set(HRMFoam_SOURCES
  HRMFoam.C
  pressureTransmissiveFvPatchScalarField.C
  coolpropmodelcalc.h coolpropmodelcalc.cpp

  buildGlobalBoundaryList.H  createFields.H    hEqn.H       omegaLES.H                                readHRMPISOControls.H  readSYLES.H                       readTransportProperties.H  setCompressibleDeltaT.H  tracer.H
  computeMassFlux.H          fe32Courant.H     lBoundRho.H  pEqn.H                                    readSealconstants.H    readThermodynamicProperties.H     rhoEqn.H                   setupSeal.H              xEqn.H
  correctPhiv.H              fortran_mangle.H  OmegaEqn.H   pressureTransmissiveFvPatchScalarField.H  readSYconstants.H      readTimeControls_variableMaxCo.H  seal.H                     sigmaEqn.H               yEqn.H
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
   ${CMAKE_CURRENT_SOURCE_DIR}
)

add_compile_definitions(USE_COOLPROP)
set(OF_VERSIONS OFesi2112)
setup_exe_target_OF(HRMFoam "${HRMFoam_SOURCES}" "${OF_INCLUDE_DIRS}" "${OF_LIBS}" "${INCLUDE_DIRS}" "libcoolprop" ""
) 
