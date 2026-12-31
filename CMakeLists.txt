cmake_minimum_required(VERSION 3.14)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${CMAKE_SOURCE_DIR}/VERSION")
file(STRINGS "${CMAKE_SOURCE_DIR}/VERSION" REAX_VERSION LIMIT_COUNT 1)
project(reax_tools VERSION ${REAX_VERSION} LANGUAGES CXX)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT DEFINED CMAKE_RUNTIME_OUTPUT_DIRECTORY)
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/bin)
endif()

option(REAX_ENABLE_THREADS "Enable multi-threaded frame processing" ON)
option(REAX_FORCE_STDCXXFS "Force linking libstdc++fs (for old GCC compatibility testing)" OFF)

file(GLOB_RECURSE SRC_FILES src/cpp/*.cpp)
list(APPEND SRC_FILES
    "${CMAKE_SOURCE_DIR}/src/cpp/fmt/format.cc"
    "${CMAKE_SOURCE_DIR}/src/cpp/fmt/os.cc"
)

add_executable(reax_tools_core ${SRC_FILES})
target_compile_definitions(reax_tools_core PRIVATE REAX_VERSION="${PROJECT_VERSION}")

target_include_directories(reax_tools_core PRIVATE
    src/cpp
    src/cpp/fmt
)

if(REAX_ENABLE_THREADS)
    find_package(Threads REQUIRED)
    target_compile_definitions(reax_tools_core PRIVATE REAX_ENABLE_THREADS=1)
    target_link_libraries(reax_tools_core PRIVATE Threads::Threads)
endif()

# Test-only SMILES targets.  The production core does not depend on them.
add_executable(smiles_selftest test/cpp/smiles_selftest.cpp src/cpp/smiles.cpp)
target_include_directories(smiles_selftest PRIVATE src/cpp)

add_executable(smiles_cli test/cpp/smiles_cli.cpp src/cpp/smiles.cpp)
target_include_directories(smiles_cli PRIVATE src/cpp)

# Native and end-to-end regression tests.
enable_testing()
add_executable(bonding_test test/cpp/bonding_test.cpp src/cpp/bonding/bm.cpp src/cpp/bonding/reduce.cpp)
target_include_directories(bonding_test PRIVATE src/cpp/bonding)
add_test(NAME bonding COMMAND bonding_test)

add_executable(cell_test test/cpp/cell_test.cpp)
target_include_directories(cell_test PRIVATE src/cpp)
add_test(NAME cell_test COMMAND cell_test)
add_test(NAME smiles_selftest COMMAND smiles_selftest)
find_package(Python3 3.8 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    add_test(NAME viz_contract COMMAND ${CMAKE_COMMAND} -E env
        "REAX_CORE=$<TARGET_FILE:reax_tools_core>" "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/test/test_viz_contract.py")
    add_test(NAME walkthrough COMMAND ${CMAKE_COMMAND} -E env
        "REAX_CORE=$<TARGET_FILE:reax_tools_core>" "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/test/test_walkthrough.py")
    add_test(NAME triclinic_dump COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/test/test_triclinic_dump.py" --core "$<TARGET_FILE:reax_tools_core>")
    add_test(NAME frame_contract COMMAND ${CMAKE_COMMAND} -E env
        "REAX_CORE=$<TARGET_FILE:reax_tools_core>" "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/test/test_frame_contract.py")
endif()

# GCC 8.x keeps std::filesystem in a separate library; GCC 9+ does not.
if(REAX_FORCE_STDCXXFS OR (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9))
    target_link_libraries(reax_tools_core PRIVATE stdc++fs)
endif()
