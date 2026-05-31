cmake_minimum_required(VERSION 3.10)
project(at3plusenc C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_C_STANDARD 11)

# C++ sources
set(CXX_SOURCES
    main.cpp
    core/encoder.cpp
    core/bitstream.cpp
    core/bitstream_base.cpp
    core/bs_encode.cpp
    core/gha.cpp
    core/mdct.cpp
    core/mdct_base.cpp
    core/tables.cpp
    core/scale.cpp
    core/psy.cpp
    core/riff_writer.cpp
)

# C sources
set(C_SOURCES
    core/kiss_fft.c
    core/kiss_fftr.c
    core/gha_core.c
    core/sle.c
    core/pqf.c
    core/atrac3plusdsp.c
)

add_executable(at3plusenc ${CXX_SOURCES} ${C_SOURCES})

target_include_directories(at3plusenc PRIVATE ${CMAKE_SOURCE_DIR} ${CMAKE_SOURCE_DIR}/core)

if(UNIX AND NOT APPLE)
    target_link_libraries(at3plusenc m)
endif()
