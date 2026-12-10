cmake_minimum_required(VERSION 3.16)
project(AmerKarimKepler VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "build type" FORCE)
endif()

add_library(kepler STATIC src/kepler.cpp)
target_include_directories(kepler PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(kepler PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang>:-Wall;-Wextra;-Wpedantic>)

add_executable(kepler-cli src/main.cpp)
target_link_libraries(kepler-cli PRIVATE kepler)

enable_testing()
add_executable(test_kepler tests/test_kepler.cpp)
target_link_libraries(test_kepler PRIVATE kepler)
add_test(NAME kepler_tests COMMAND test_kepler)

include(GNUInstallDirs)
install(TARGETS kepler kepler-cli)
install(FILES include/kepler.hpp DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
