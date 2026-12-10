cmake_minimum_required(VERSION 3.20)
project(ASC_ode)

set (CMAKE_CXX_STANDARD 20)


include_directories(src nanoblas/src)

add_subdirectory (nanoblas)

add_subdirectory (mechsystem)

add_executable (test_ode demos/test_ode.cpp)
target_link_libraries (test_ode PUBLIC nanoblas)

add_executable (demo_autodiff demos/demo_autodiff.cpp)
target_link_libraries (demo_autodiff PUBLIC nanoblas)

add_executable(legendre_poly src/18.5_legendre_poly.cpp)
add_executable(pendulum src/18.6_pendulum.cpp)

# Task 17.2.2 and 17.4.1: Time-stepping methods
add_executable(task17
    src/17.2.2_time_stepping_methods.cpp
    src/17.4.1_implicit_and_crank_nicolson.cpp
    src/17.4.1_convergence.cpp
    src/17.4.1_electric_network.cpp
)
target_link_libraries(task17 PUBLIC nanoblas)

# Catch2 automated convergence tests
include(CTest)
include(FetchContent)

FetchContent_Declare(
    Catch2
    GIT_REPOSITORY https://github.com/catchorg/Catch2.git
    GIT_TAG v3.7.1
)

FetchContent_MakeAvailable(Catch2)

add_executable(test_convergence
    tests/test_convergence.cpp
)

target_link_libraries(test_convergence
    PRIVATE nanoblas Catch2::Catch2WithMain
)

add_test(
    NAME convergence_order_test
    COMMAND test_convergence
)

# Task 19.5: Runge-Kutta methods
add_executable(task19
    src/19.5_runge_kutta_main.cpp
    src/19.5.1_compare_methods.cpp
    src/19.5.2_butcher_check.cpp
    src/19.5.3_convergence.cpp
    src/19.5.4_gauss_points.cpp
)
target_link_libraries(task19 PUBLIC nanoblas)

# Exercise 21.8: mechanical systems (one executable for all parts)
add_executable(task21
    src/21.8_mechanical_main.cpp
    src/21.8.1_jacobian_check.cpp
    src/21.8.1_structures.cpp
    src/21.8.2_pendulum_energy.cpp
    src/21.8.2_verlet_chain.cpp
    src/21.8.2_pendulum_dae.cpp
)
target_link_libraries(task21 PUBLIC nanoblas)
target_include_directories(task21 PRIVATE mechsystem)

# Task 20.6.1:  Automatic step-size control
add_executable(task20_6_1
    src/20.6.1_adaptive_solver.cpp
)
target_link_libraries(task20_6_1 PUBLIC nanoblas)

# Task 20.6.2: Bogacki-Shampine embedded Runge-Kutta method
add_executable(task20_6_2
    src/20.6.2_bogacki_shampine.cpp
)
target_link_libraries(task20_6_2 PUBLIC nanoblas)

# Task 20.6.3: Test adaptive step-size control
add_executable(task20_6_3
    src/20.6.3_step_size_control.cpp
)
target_link_libraries(task20_6_3 PUBLIC nanoblas)

# Task 20.6.4: Arenstorf orbit with adaptive step-size control
add_executable(task20_6_4
    src/20.6.4_arenstorf_orbit.cpp
)
target_link_libraries(task20_6_4 PUBLIC nanoblas)

# Task 20.6.5: Oregonator with explicit and implicit adaptive methods
add_executable(task20_6_5
    src/20.6.5_oregonator.cpp
)
target_link_libraries(task20_6_5 PUBLIC nanoblas)