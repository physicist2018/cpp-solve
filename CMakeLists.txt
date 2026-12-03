cmake_minimum_required(VERSION 3.20)

project(csolve VERSION 1.0.6 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Version reported by `csolve --version`. Bump PROJECT_VERSION above; CI may
# override it with -DCSOLVE_VERSION_OVERRIDE=<version> (e.g. from the git tag).
set(CSOLVE_VERSION_OVERRIDE "" CACHE STRING
    "Override version string reported by csolve --version")
set(CSOLVE_VERSION_STRING "${PROJECT_VERSION}")
if(CSOLVE_VERSION_OVERRIDE)
  set(CSOLVE_VERSION_STRING "${CSOLVE_VERSION_OVERRIDE}")
endif()

option(CSOLVE_BUILD_TESTS "Build csolve tests" ON)
option(CSOLVE_FETCH_EIGEN "Download Eigen if it is not installed" ON)
option(CSOLVE_EMBED_BASES "Embed built-in tables into the binary" ON)
option(CSOLVE_PLOT_INTERNAL "Native SVG plotting backend (Signalsmith plot)" ON)
option(CSOLVE_BUILD_GUI "Build the Dear ImGui desktop application" OFF)

# --- Eigen ---------------------------------------------------------------
find_package(Eigen3 3.3 QUIET NO_MODULE)
if(NOT Eigen3_FOUND)
  if(NOT CSOLVE_FETCH_EIGEN)
    message(FATAL_ERROR "Eigen3 not found. Install it or enable CSOLVE_FETCH_EIGEN")
  endif()
  include(FetchContent)
  if(POLICY CMP0135)
    cmake_policy(SET CMP0135 NEW)
  endif()
  FetchContent_Declare(
    eigen
    URL https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
    SOURCE_SUBDIR cmake/do-not-configure
  )
  FetchContent_MakeAvailable(eigen)
  add_library(Eigen3::Eigen INTERFACE IMPORTED)
  set_target_properties(Eigen3::Eigen PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${eigen_SOURCE_DIR}")
endif()

# --- embedded tables -----------------------------------------------------
set(CSOLVE_EMBED_SRC)
if(CSOLVE_EMBED_BASES)
  add_executable(csolve_embed_gen tools/embed_tables.cpp)

  file(GLOB _csolve_base_sets LIST_DIRECTORIES true CONFIGURE_DEPENDS
       "${CMAKE_CURRENT_SOURCE_DIR}/bases/*")
  set(CSOLVE_BASE_TABLES)
  foreach(_set IN LISTS _csolve_base_sets)
    if(IS_DIRECTORY "${_set}/average")
      file(GLOB _tables CONFIGURE_DEPENDS "${_set}/average/*/data.txt")
      list(APPEND CSOLVE_BASE_TABLES ${_tables})
    endif()
  endforeach()

  set(CSOLVE_GEN_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated")
  set(CSOLVE_EMBED_CPP "${CSOLVE_GEN_DIR}/embedded_bases.cpp")
  file(MAKE_DIRECTORY "${CSOLVE_GEN_DIR}")
  add_custom_command(
    OUTPUT "${CSOLVE_EMBED_CPP}"
    COMMAND csolve_embed_gen --root "${CMAKE_CURRENT_SOURCE_DIR}/bases"
                             --out "${CSOLVE_EMBED_CPP}"
    DEPENDS csolve_embed_gen ${CSOLVE_BASE_TABLES}
    COMMENT "Embedding built-in cross-section tables"
    VERBATIM)
  set(CSOLVE_EMBED_SRC "${CSOLVE_EMBED_CPP}")
endif()

# --- plotting backend ----------------------------------------------------
set(CSOLVE_PLOT_SRC)
if(CSOLVE_PLOT_INTERNAL)
  set(CSOLVE_PLOT_SRC src/plot_internal.cpp)
endif()

# --- core library --------------------------------------------------------
add_library(csolve_core
  src/common.cpp
  src/spline.cpp
  src/linalg.cpp
  src/basis.cpp
  src/monotone.cpp
  src/tables.cpp
  src/kernels.cpp
  src/design.cpp
  src/inverse.cpp
  src/ensemble.cpp
  src/smoothing.cpp
  src/stats.cpp
  src/depol.cpp
  src/spectra.cpp
  src/mixture.cpp
  src/prepare.cpp
  src/plot.cpp
  ${CSOLVE_PLOT_SRC}
  src/batch.cpp
  src/profile.cpp
  src/json.cpp
  src/args.cpp
  src/console.cpp
  src/report.cpp
  src/report_doc.cpp
  src/service.cpp
  src/run.cpp
  src/embedded.cpp
  ${CSOLVE_EMBED_SRC}
)
target_include_directories(csolve_core PUBLIC src)
if(CSOLVE_PLOT_INTERNAL)
  # Vendored, header-only Signalsmith plot (0BSD). SYSTEM keeps its warnings
  # out of the project's -Wall -Wextra -Wpedantic build.
  target_include_directories(csolve_core SYSTEM PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/third_party")
  target_compile_definitions(csolve_core PRIVATE CSOLVE_PLOT_INTERNAL)
endif()
target_link_libraries(csolve_core PUBLIC Eigen3::Eigen)
target_compile_features(csolve_core PUBLIC cxx_std_23)
target_compile_definitions(csolve_core PRIVATE CSOLVE_VERSION="${CSOLVE_VERSION_STRING}")
if(NOT CSOLVE_EMBED_BASES)
  target_compile_definitions(csolve_core PRIVATE CSOLVE_NO_EMBEDDED_TABLES)
endif()

if(MSVC)
  target_compile_options(csolve_core PRIVATE /W4 /permissive- /utf-8)
else()
  target_compile_options(csolve_core PRIVATE -Wall -Wextra -Wpedantic)
endif()

# --- binary --------------------------------------------------------------
add_executable(csolve src/main.cpp)
target_link_libraries(csolve PRIVATE csolve_core)

# --- tests ---------------------------------------------------------------
if(CSOLVE_BUILD_TESTS)
  enable_testing()
  add_executable(csolve_tests
    tests/test_main.cpp
    tests/test_numeric.cpp
    tests/test_pipeline.cpp
    tests/test_report.cpp
    tests/test_plot_internal.cpp
    tests/test_service.cpp
    tests/test_settings.cpp
    gui/settings.cpp
  )
  target_link_libraries(csolve_tests PRIVATE csolve_core)
  target_include_directories(csolve_tests PRIVATE tests gui)
  target_compile_definitions(csolve_tests PRIVATE
    CSOLVE_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
  if(CSOLVE_PLOT_INTERNAL)
    target_compile_definitions(csolve_tests PRIVATE CSOLVE_PLOT_INTERNAL)
  endif()
  if(MSVC)
    target_compile_options(csolve_tests PRIVATE /utf-8)
  endif()
  add_test(NAME csolve_tests COMMAND csolve_tests)
endif()

# --- GUI (Dear ImGui + ImPlot) ------------------------------------------
if(CSOLVE_BUILD_GUI)
  add_subdirectory(gui)
endif()
