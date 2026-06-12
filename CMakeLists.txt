cmake_minimum_required(VERSION 3.10)
project(CryptoSimulator)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)


include_directories(include)


add_executable(main 
    src/main.cpp
)
target_compile_options(main PRIVATE
    -Wall
    -Wextra
    -O3
    -march=native -flto -fno-exceptions -DNDEBUG
)