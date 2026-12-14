cmake_minimum_required(VERSION 3.16)
project(ThesisSimulators LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Every simulator executable lands in build/bin/.
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

add_subdirectory(external/hb-lattice)
add_subdirectory(external/LatticeWater)

# Most MPI processes grancan accepts: one temperature per process. Set from .env by the Makefile.
set(LATTICEWATER_MAX_PROCS 16 CACHE STRING "LatticeWater's MAX_PROCS")
target_compile_definitions(grancan PRIVATE MAX_PROCS=${LATTICEWATER_MAX_PROCS})
