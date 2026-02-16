cmake_minimum_required(VERSION 3.16)
project(propagator LANGUAGES CXX)

# ── C++ standard (Kokkos ≥ 3.7 requires C++17) ─────────────────
set(CMAKE_CXX_STANDARD          17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS        OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

# ── Find Kokkos ─────────────────────────────────────────────────
# Option A: Kokkos is already installed  (find_package)
# Option B: Kokkos lives in a subdirectory (add_subdirectory)
#
# For a pre-installed Kokkos, just do:
#   cmake -DKokkos_ROOT=/path/to/kokkos/install ..
#
# For an in-tree build, uncomment the add_subdirectory line below
# and set KOKKOS_SRC to the Kokkos source tree.
#
# set(KOKKOS_SRC "${CMAKE_SOURCE_DIR}/../kokkos" CACHE PATH "Kokkos source")
# add_subdirectory(${KOKKOS_SRC} ${CMAKE_BINARY_DIR}/kokkos)

find_package(Kokkos REQUIRED)

# ── Build the executable ────────────────────────────────────────
add_executable(propagate
    src/main.cpp
    src/propagate.cpp
)

target_link_libraries(propagate PRIVATE Kokkos::kokkos)

target_compile_options(propagate PRIVATE
    $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra>
)

# ── Install / Pack (optional) ───────────────────────────────────
install(TARGETS propagate RUNTIME DESTINATION bin)
include(CPack)