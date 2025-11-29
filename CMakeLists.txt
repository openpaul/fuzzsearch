cmake_minimum_required(VERSION 3.18)
project(search_proteins LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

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
