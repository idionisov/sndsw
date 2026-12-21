# Create a library called "libnutaudet” which includes the source files given in
# the array .
# The extension is already found.  Any number of sources could be listed here.

set(INCLUDE_DIRECTORIES
${BASE_INCLUDE_DIRECTORIES}
${CMAKE_SOURCE_DIR}/shipdata
${CMAKE_SOURCE_DIR}/shipLHC
${CMAKE_SOURCE_DIR}/veto
${CMAKE_SOURCE_DIR}/genfit/core/include
${CMAKE_SOURCE_DIR}/genfit/trackReps/include
${CMAKE_SOURCE_DIR}/genfit/include/genfit
${CMAKE_SOURCE_DIR}/genfit/fields/include
${GEANT4_INCLUDE_DIR}
${GEANT4_VMC_INCLUDE_DIR}
)

include_directories( ${INCLUDE_DIRECTORIES} ${VMC_INCLUDE_DIRS} ${FAIRROOT_INCLUDE_DIR} ${FairLogger_INCDIR} ${FMT_INCLUDE_DIR}
)
include_directories(SYSTEM ${SYSTEM_INCLUDE_DIRECTORIES})

# Geant4 and Geant4 VMC libraries (MuFilter: G4EmSaturation)
get_filename_component(G4_LIBRARY_DIR "${GEANT4_INCLUDE_DIR}/../../lib64" ABSOLUTE)
get_filename_component(G4VMC_LIBRARY_DIR "${GEANT4_VMC_INCLUDE_DIR}/../../lib" ABSOLUTE)

set(LINK_DIRECTORIES
${ROOT_LIBRARY_DIR}
${FAIRROOT_LIBRARY_DIR}

)
 
link_directories( ${LINK_DIRECTORIES})

set(SRCS
Floor.cxx
boxTarget.cxx
EmulsionDet.cxx
EmulsionDetPoint.cxx
EmulsionDetContFact.cxx
Scifi.cxx
ScifiPoint.cxx
SiPMqdcCalibrationConstants.cxx
MuFilter.cxx
MuFilterBar.cxx
ScifiFiber.cxx
TOFPET.cxx
MuFilterPoint.cxx
MuFilterHit.cxx
sndScifiHit.cxx
sndCluster.cxx
SNDLHCEventHeader.cxx
sndRecoTrack.cxx
DriftTube.cxx
DriftTubePoint.cxx
DriftTubeHit.cxx
)

Set(HEADERS )
Set(LINKDEF shipLHCLinkDef.h)
Set(LIBRARY_NAME shipLHC)
Set(DEPENDENCIES Base ShipData GeoBase ParBase Geom Core genfit
    ${G4VMC_LIBRARY_DIR}/libgeant4vmc.so ${G4_LIBRARY_DIR}/libG4processes.so ${G4_LIBRARY_DIR}/libG4track.so
    ${G4_LIBRARY_DIR}/libG4materials.so ${G4_LIBRARY_DIR}/libG4particles.so ${G4_LIBRARY_DIR}/libG4global.so)

include(FindPythonInterp)
list(APPEND PYTHONPATH  "${CMAKE_SOURCE_DIR}/shipLHC/scripts")
list(APPEND PYTHONPATH  "${CMAKE_SOURCE_DIR}/shipLHC/python")
list(APPEND PYTHONPATH  "${CMAKE_SOURCE_DIR}/shipLHC/rawData")

GENERATE_LIBRARY()
