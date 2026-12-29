cmake_minimum_required(VERSION 3.16)
project(gdal_mesh VERSION 0.0.1 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(GDAL 3.12 CONFIG REQUIRED)

# GDAL loads plugins named gdal_<NAME> from GDAL_DRIVER_PATH.
add_library(gdal_MESH MODULE
  src/meshdriver.cpp
  src/meshio.cpp
  src/meshalg_create.cpp
  src/meshalg_info.cpp)
set_target_properties(gdal_MESH PROPERTIES PREFIX "")
target_link_libraries(gdal_MESH PRIVATE GDAL::GDAL)
target_include_directories(gdal_MESH SYSTEM PRIVATE third_party)

# The worker on its own, without GDAL.
add_executable(test_pool tests/test_pool.cpp)
target_include_directories(test_pool PRIVATE src)
target_include_directories(test_pool SYSTEM PRIVATE third_party)

foreach(t gdal_MESH test_pool)
  target_compile_options(${t} PRIVATE
    $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra>)
endforeach()

include(GNUInstallDirs)
set(GDAL_MESH_PLUGIN_DIR "${CMAKE_INSTALL_LIBDIR}/gdalplugins" CACHE STRING
    "Install directory for the plugin, relative to the install prefix or absolute")
install(TARGETS gdal_MESH LIBRARY DESTINATION ${GDAL_MESH_PLUGIN_DIR})

enable_testing()
add_test(NAME pool COMMAND test_pool)
# Setting GDAL_DRIVER_PATH hides GDAL's own plugin directory, so list it too.
find_program(GDAL_MESH_GDAL_CONFIG gdal-config)
if(GDAL_MESH_GDAL_CONFIG)
  execute_process(COMMAND ${GDAL_MESH_GDAL_CONFIG} --plugindir
                  OUTPUT_VARIABLE GDAL_OWN_PLUGIN_DIR
                  OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
endif()
foreach(fmt CSV Parquet Arrow)
  add_test(NAME cli-${fmt}
    COMMAND ${CMAKE_COMMAND} -E env
            "GDAL_DRIVER_PATH=$<TARGET_FILE_DIR:gdal_MESH>:${GDAL_OWN_PLUGIN_DIR}"
            sh ${CMAKE_CURRENT_SOURCE_DIR}/tests/cli.sh
            ${CMAKE_CURRENT_BINARY_DIR}/test-${fmt} ${fmt})
  set_tests_properties(cli-${fmt} PROPERTIES SKIP_RETURN_CODE 77)
endforeach()
