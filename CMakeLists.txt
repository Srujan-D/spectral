cmake_minimum_required(VERSION 3.21)
project(spectral LANGUAGES C CXX)

include(FetchContent)
find_path(EIGEN_PARENT eigen3/Eigen/Dense REQUIRED)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_POLICY_VERSION_MINIMUM 3.5)
set(ENABLE_MKL_PARDISO OFF CACHE BOOL "")
set(CTRLC OFF CACHE BOOL "")
FetchContent_Declare(osqp
  GIT_REPOSITORY https://github.com/osqp/osqp.git
  GIT_TAG 97050184aa2cbebe446ae02d1f8b811243e180d6 # v0.5.0
  GIT_SUBMODULES lin_sys/direct/qdldl/qdldl_sources)
FetchContent_MakeAvailable(osqp)

# Keep the original include spelling and source files intact.
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/include/osqp")
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/include/osqp/osqp.h" "#include <osqp.h>\n")

# The historical wrappers share files with the simulation scripts. Seed a
# writable workspace once so that running them cannot overwrite the archive.
set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/runs")
file(MAKE_DIRECTORY "${run_dir}/replan_cont/slt" "${run_dir}/diff_replan_cont")
foreach(input IN ITEMS examples/c_road_s1_2.txt examples/c_road_s1_3.txt
    results/archive/s1_cub_3d_3.txt results/archive/s1_slt_3d_2.txt
    results/archive/s1_slt_3d_201.txt results/archive/s1_slt_3d_1.txt)
  get_filename_component(name "${input}" NAME)
  if(NOT EXISTS "${run_dir}/${name}")
    configure_file("${input}" "${run_dir}/${name}" COPYONLY)
  endif()
endforeach()

# Both solvers define the same C++ class. Build them as separate libraries.
function(spectral_library mode solver)
  add_library(${mode} SHARED src/${mode}_wrapper.cpp src/${solver}.cc
    src/logging.cc src/piecewise_jerk_problem.cc)
  target_compile_features(${mode} PRIVATE cxx_std_17)
  target_include_directories(${mode} PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/include" "${EIGEN_PARENT}")
  target_precompile_headers(${mode} PRIVATE <array> <chrono> <cstring> <iomanip>)
  target_compile_definitions(${mode} PRIVATE SPECTRAL_RUN_DIR="${run_dir}/")
  target_link_libraries(${mode} PRIVATE osqpstatic ${CMAKE_DL_LIBS})
endfunction()
spectral_library(trp solve_3d)
spectral_library(cub cuboid_3d)

include(CTest)
if(BUILD_TESTING)
  find_package(Python3 COMPONENTS Interpreter REQUIRED)
  add_test(NAME wrappers COMMAND "${Python3_EXECUTABLE}" -m unittest discover -s tests)
  set_tests_properties(wrappers PROPERTIES WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    ENVIRONMENT "SPECTRAL_BUILD_DIR=$<TARGET_FILE_DIR:trp>;PYTHONDONTWRITEBYTECODE=1")
endif()
