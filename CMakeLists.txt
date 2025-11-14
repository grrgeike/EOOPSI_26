cmake_minimum_required(VERSION 3.16)
project(ObliviousDictionary CXX)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)


#----------------------找到NTL----------------------------#
find_path( NTL_INCLUDE_DIR
  NAMES NTL/GF2E.h
  PATHS /usr/local/include /usr/include
)
find_library( NTL_LIBRARY
  NAMES ntl libntl
  PATHS /usr/local/lib /usr/lib
)

# if ( NOT NTL_INCLUDE_DIR OR NOT NTL_LIBRARY )
#   message(FATAL_ERROR "找不到 NTL！请确认你已 sudo make install 并且头文件在 /usr/local/include/NTL，库在 /usr/local/lib")
# endif()
# message(STATUS "Found NTL include = ${NTL_INCLUDE_DIR}")
# message(STATUS "Found NTL lib     = ${NTL_LIBRARY}")

#----------------------找到libscapi---xxHash-------------------------#
include_directories(${CMAKE_SOURCE_DIR}/libscapi-master/include)
include_directories(${CMAKE_SOURCE_DIR}/xxHash-dev)

#----------------------启用多线程-------------------------#
find_package(Threads REQUIRED)
find_package(OpenMP REQUIRED)


add_executable(merged
  merged.cpp
  ObliviousDictionary.cpp
)

add_executable(main
  main.cpp
  ObliviousDictionary.cpp
)

add_executable(merged2
  merged2.cpp
  ObliviousDictionary.cpp

)


target_link_libraries(merged
  ${CMAKE_SOURCE_DIR}/libscapi-master/build/libscapi.a
  /usr/local/lib/libntl.a
  gmpxx
  gmp
  xxhash
  ssl
  crypto
  Threads::Threads
)

target_link_libraries(merged2
  ${CMAKE_SOURCE_DIR}/libscapi-master/build/libscapi.a
  /usr/local/lib/libntl.a
  gmp
  gmpxx
  xxhash
  ssl
  crypto
  Threads::Threads
)

target_link_libraries(main
  ${CMAKE_SOURCE_DIR}/libscapi-master/build/libscapi.a
  /usr/local/lib/libntl.a
  gmpxx
  gmp
  xxhash
  ssl
  crypto
  Threads::Threads
  OpenMP::OpenMP_CXX
)
