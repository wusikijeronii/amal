cmake_minimum_required(VERSION 3.17)

if(NOT DEFINED ACBT_PROJECT_LOADED)
    include(cmake/project.cmake)
endif()

project(amal
    VERSION 0.0.1
    LANGUAGES CXX C
    DESCRIPTION "Application Math Library")

if(NOT DEFINED ACBT_LOADED)
    include(cmake/utils.cmake)
endif()

add_subdirectory(scripts)

add_library(${PROJECT_NAME} INTERFACE)

target_include_directories(${PROJECT_NAME}
    INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/scripts>
    $<INSTALL_INTERFACE:include>
)

add_dependencies(${PROJECT_NAME} amal_generated_headers)

target_link_libraries(${PROJECT_NAME} INTERFACE acul)

if(BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
