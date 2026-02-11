cmake_minimum_required(VERSION 3.18)
project(search_proteins LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Set default build type to Release for production
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Add optimization flags for Release mode
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -march=native")

include(FetchContent)
FetchContent_Declare(
  seqan3
  GIT_REPOSITORY https://github.com/seqan/seqan3.git
  GIT_TAG        main
)
FetchContent_MakeAvailable(seqan3)

add_executable(fuzzsearch fuzzsearch.cpp)
target_link_libraries(fuzzsearch PRIVATE seqan3::seqan3)
target_compile_options(fuzzsearch PRIVATE -Wno-interference-size)
