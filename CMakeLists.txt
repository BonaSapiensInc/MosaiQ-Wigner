cmake_minimum_required(VERSION 3.20)

project(MosaiQ_Wigner VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# When consumed as a sibling of MosaiQ-Keldysh, skip the standalone ctest binary.
option(MOSAIQ_WIGNER_AS_SUBPROJECT
    "Build MosaiQ-Wigner for parent CMake consumption" OFF)
option(MOSAIQ_WIGNER_BUILD_TESTS
    "Build MosaiQ-Wigner self-contained tests" ON)
option(BUILD_TESTING "Build MosaiQ-Wigner self-contained tests" ON)

if(MOSAIQ_WIGNER_AS_SUBPROJECT)
    set(MOSAIQ_WIGNER_BUILD_TESTS OFF CACHE BOOL
        "Build MosaiQ-Wigner self-contained tests" FORCE)
    set(BUILD_TESTING OFF CACHE BOOL
        "Build MosaiQ-Wigner self-contained tests" FORCE)
endif()

add_library(mosaiq_wigner STATIC
    src/WignerSymbols.cpp
    src/RotationMatrix.cpp
    src/SpaceGroup.cpp
    src/BrillouinZone.cpp
    src/BlochTransport.cpp
    src/Wigner9j.cpp
    src/JacobiRecoupling.cpp
    src/Su3Algebra.cpp
    src/SymmetricGroupCfp.cpp
    src/HelicityCubicIrreps.cpp
    src/ElectroweakSymmetry.cpp
)

add_library(mosaiq::wigner ALIAS mosaiq_wigner)

target_include_directories(mosaiq_wigner
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
)

target_compile_features(mosaiq_wigner PUBLIC cxx_std_20)

if(MSVC)
    target_compile_options(mosaiq_wigner PRIVATE /W4)
else()
    target_compile_options(mosaiq_wigner PRIVATE -Wall -Wextra -Wpedantic)
endif()

if(MOSAIQ_WIGNER_BUILD_TESTS AND BUILD_TESTING)
    include(CTest)
    enable_testing()

    add_executable(mosaiq_wigner_tests tests/test_wigner.cpp)
    target_link_libraries(mosaiq_wigner_tests PRIVATE mosaiq::wigner)

    if(MSVC)
        target_compile_options(mosaiq_wigner_tests PRIVATE /W4)
    else()
        target_compile_options(mosaiq_wigner_tests PRIVATE -Wall -Wextra -Wpedantic)
    endif()

    add_test(NAME mosaiq_wigner_tests COMMAND mosaiq_wigner_tests)

    add_executable(mosaiq_wigner_faddeev_tests tests/test_wigner_faddeev.cpp)
    target_link_libraries(mosaiq_wigner_faddeev_tests PRIVATE mosaiq::wigner)

    if(MSVC)
        target_compile_options(mosaiq_wigner_faddeev_tests PRIVATE /W4)
    else()
        target_compile_options(mosaiq_wigner_faddeev_tests PRIVATE -Wall -Wextra -Wpedantic)
    endif()

    add_test(NAME mosaiq_wigner_faddeev_tests COMMAND mosaiq_wigner_faddeev_tests)
endif()
