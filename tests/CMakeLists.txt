# Unit tests for range-solver-lib (QTest based).
#
# Enabled by configuring the project with -DRANGE_BUILD_TESTS=ON.
# Run with `ctest` from the build directory.

find_package(Qt6 REQUIRED COMPONENTS Test)

if(WIN32 AND CMAKE_VERSION VERSION_LESS 3.22)
    message(FATAL_ERROR "Windows QTest execution requires CMake 3.22 or newer for ENVIRONMENT_MODIFICATION")
endif()

set(CMAKE_AUTOMOC ON)

set(range_solver_lib_tests
    tst_structural_piezo_axial_native_run
    tst_structural_piezo_axial_operators
    tst_structural_truss_damped_forcing
    tst_native_result_frame_observer
    tst_scales
    tst_local_rotation
    tst_iteration_info_value
    tst_matrix_solver
    tst_equation_book
    tst_solver_acoustic
    tst_solver_stress
    tst_structural_solver_gate
    tst_eigen_value_solver
    tst_modal_damping
    tst_structural_linear_model
    tst_parallel_execution_context
    tst_structural_dynamics_integrator
    tst_structural_cable_kernel
    tst_structural_cable_control_input
    tst_structural_cable_equilibrium
    tst_structural_truss_arc_length
    tst_structural_truss_assembly
    tst_structural_truss_dynamics
    tst_structural_truss_dynamics_fe
    tst_structural_cable_fe
    tst_structural_piezo_kernel
    tst_structural_piezo_material_ops
    tst_structural_piezo_beam_layer_kernel
    tst_structural_piezo_plate_mitc4_kernel
    tst_structural_piezo_electrical_system
    tst_structural_piezo_native_readout
    tst_structural_piezo_layered_mesh
    tst_structural_piezo_layered_model_adapter
    tst_structural_piezo_layered_dynamics
    tst_structural_piezo_layered_native_run
    tst_structural_piezo_layered_beam_oracle
    tst_structural_piezo_layered_plate_oracle
    tst_structural_piezo_solid
    tst_structural_piezo_fe
    tst_structural_control_force_map
    tst_structural_control_conditioner
    tst_structural_control_runtime_parameters
    tst_structural_runtime_parameters_fe
    tst_structural_typed_control
    tst_structural_native_control
    tst_structural_dynamics_fe
    tst_structural_dynamics_beam
    tst_structural_dynamics_loads
    tst_structural_dynamics_support
    tst_structural_dynamics_restart_io
    tst_structural_dynamics_failure_atomicity
    tst_structural_dynamics_rotational_initial
    tst_structural_dynamics_parallel_repro
    tst_structural_temperature_field
    tst_structural_heat_certification
    tst_structural_reference_thermal_mass
    tst_structural_cable_dynamics
    tst_structural_cable_restart
    tst_structural_cable_control
    tst_structural_thermal_prestress_modal
    tst_structural_piezo_coupled_1d
    tst_structural_heat_stress_coupling
    tst_structural_monitor_output_concurrency
    tst_structural_thermal_bending
    tst_structural_piezo_network_fe
    tst_structural_piezo_beam_fe
    tst_structural_thermal_control
    tst_structural_thermo_coupled_1d
    tst_structural_thermo_coupled_fe_adapter
    tst_structural_thermo_monolithic_1d
    tst_structural_thermo_monolithic_1d_fe_adapter
)

foreach(test_name IN LISTS range_solver_lib_tests)
    qt_add_executable(${test_name} ${test_name}.cpp)
    target_link_libraries(${test_name}
        PRIVATE
            range-solver-lib
            Qt6::Test
    )
    if(test_name STREQUAL "tst_structural_native_control")
        add_test(NAME ${test_name} COMMAND ${test_name}
            -o "${CMAKE_CURRENT_BINARY_DIR}/native-control-core-detail.txt,txt" -o -,txt)
    elseif(test_name MATCHES "^tst_structural_piezo_(material_ops|beam_layer_kernel|plate_mitc4_kernel|electrical_system|native_readout|solid|axial_.*|layered_.*)$" OR test_name STREQUAL "tst_structural_truss_damped_forcing")
        add_test(NAME ${test_name} COMMAND ${test_name}
            -o "${CMAKE_CURRENT_BINARY_DIR}/${test_name}-detail.txt,txt" -o -,txt)
    else()
        add_test(NAME ${test_name} COMMAND ${test_name})
    endif()
    if(WIN32)
        set_tests_properties(${test_name} PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:Qt6::Core>")
    endif()
endforeach()

# This acceptance test launches the actual native solver, never a mock process.
# TARGET_FILE remains valid for multi-config builds and non-sibling layouts.
add_dependencies(tst_structural_piezo_fe fea-solver)
target_compile_definitions(tst_structural_piezo_fe PRIVATE
    RANGE_PIEZO_FEA_SOLVER="$<TARGET_FILE:fea-solver>")
