cmake_minimum_required(VERSION 3.15)
project(dG_FEM)


set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# 1. Автоматически скачиваем spdlog с GitHub
include(FetchContent)
FetchContent_Declare(
    spdlog
    GIT_REPOSITORY https://github.com/gabime/spdlog.git
    GIT_TAG v1.17.0
)
FetchContent_MakeAvailable(spdlog)


# === NLOHMANN JSON ===
FetchContent_Declare(
    json
    GIT_REPOSITORY https://github.com/nlohmann/json.git
    GIT_TAG        v3.11.3
)
FetchContent_MakeAvailable(json)

include_directories(include)

file(GLOB SOURCES "src/*.cpp" "src/problems/*.cpp")

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}/bin")

add_executable(${PROJECT_NAME} ${SOURCES}
    include/problems/smooth_manufactured_problem.hpp)

add_custom_target(ensure_data ALL
    COMMAND ${CMAKE_COMMAND}
        -DSOURCE_DIR=${CMAKE_SOURCE_DIR}/data
        -DDEST_DIR=${CMAKE_BINARY_DIR}/data
        -P ${CMAKE_SOURCE_DIR}/cmake/copy_data.cmake
    COMMENT "Ensuring data directory exists (copy if available)"
)
add_dependencies(${PROJECT_NAME} ensure_data)

# Макрос для определения рабочей директории
add_definitions(-DPROJECT_ROOT="${CMAKE_SOURCE_DIR}")

target_link_libraries(dG_FEM PRIVATE spdlog::spdlog_header_only nlohmann_json::nlohmann_json) 

# set(CMAKE_BUILD_TYPE Release)

