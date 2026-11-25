cmake_minimum_required(VERSION 3.20)

project(MosaiQ_Wigner VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(BUILD_TESTING "Build MosaiQ-Wigner self-contained tests" ON)

add_library(mosaiq_wigner STATIC
    src/WignerSymbols.cpp
    src/RotationMatrix.cpp
    src/SpaceGroup.cpp
    src/BrillouinZone.cpp
    src/BlochTransport.cpp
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

if(BUILD_TESTING)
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
endif()
