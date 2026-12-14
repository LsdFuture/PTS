cmake_minimum_required(VERSION 3.25)

project(
    pts
    VERSION 0.1.0
    DESCRIPTION "Windows real-time two-phase simulation core"
    LANGUAGES C CXX
)

if(NOT WIN32)
    message(FATAL_ERROR "PTS first release supports Windows x64 only.")
endif()

if(NOT CMAKE_SIZEOF_VOID_P EQUAL 8)
    message(FATAL_ERROR "PTS requires a 64-bit toolchain.")
endif()


find_package(nlohmann_json CONFIG REQUIRED)
find_package(CLI11 CONFIG REQUIRED)
find_package(flatbuffers CONFIG REQUIRED)

set(PTS_GENERATED_DIR "${CMAKE_BINARY_DIR}/generated")
set(PTS_MODEL_IR_HEADER "${PTS_GENERATED_DIR}/model_ir_generated.h")
add_custom_command(
    OUTPUT "${PTS_MODEL_IR_HEADER}"
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${PTS_GENERATED_DIR}"
    COMMAND "$<TARGET_FILE:flatbuffers::flatc>"
        --cpp --scoped-enums -o "${PTS_GENERATED_DIR}"
        "${CMAKE_SOURCE_DIR}/flatbuffers/model_ir.fbs"
    DEPENDS "${CMAKE_SOURCE_DIR}/flatbuffers/model_ir.fbs" flatbuffers::flatc
    VERBATIM
)
add_custom_target(pts_model_ir_generated DEPENDS "${PTS_MODEL_IR_HEADER}")

add_subdirectory(third_party/SEUIF97-1.2.2 EXCLUDE_FROM_ALL)

set(SUITESPARSE_ENABLE_PROJECTS "klu;amd;colamd" CACHE STRING "" FORCE)
set(KLU_USE_CHOLMOD OFF CACHE BOOL "" FORCE)
set(SUITESPARSE_REQUIRE_BLAS OFF CACHE BOOL "" FORCE)
set(BLA_VENDOR "Generic" CACHE STRING "" FORCE)
set(SUITESPARSE_USE_OPENMP OFF CACHE BOOL "" FORCE)
set(SUITESPARSE_CONFIG_USE_OPENMP OFF CACHE BOOL "" FORCE)
set(BUILD_SHARED_LIBS ON CACHE BOOL "" FORCE)
set(BUILD_STATIC_LIBS OFF CACHE BOOL "" FORCE)
set(SUITESPARSE_DEMOS OFF CACHE BOOL "" FORCE)
add_subdirectory(third_party/SuiteSparse-7.12.2 EXCLUDE_FROM_ALL)

add_library(pts_core STATIC
    src/api/runtime_api.cpp
    src/devices/actuated_valve.cpp
    src/devices/check_valve.cpp
    src/devices/centrifugal_pump.cpp
    src/devices/compressible_gas_compressor.cpp
    src/devices/compressible_gas_turbine.cpp
    src/devices/compressible_rotating_machine_performance.cpp
    src/devices/condenser_air_removal_device.cpp
    src/devices/double_inertia_shaft.cpp
    src/devices/electrical_machine.cpp
    src/devices/finite_thermal_connection.cpp
    src/physics/vessel_heat_contact.cpp
    src/devices/ideal_shaft_connection.cpp
    src/devices/multi_medium_recuperator.cpp
    src/devices/multi_medium_recuperator_equation_block.cpp
    src/devices/moisture_separator_reheater.cpp
    src/devices/closed_feedwater_heater.cpp
    src/devices/deaerator.cpp
    src/devices/once_through_steam_generator.cpp
    src/devices/pwr_u_tube_steam_generator.cpp
    src/devices/rotating_hydraulic_characteristic.cpp
    src/devices/steam_turbine_stage_group.cpp
    src/devices/shell_and_tube_surface_condenser.cpp
    src/devices/single_phase_compressible_control_volume.cpp
    src/devices/single_phase_compressible_flow_connection.cpp
    src/devices/surge_tank.cpp
    src/devices/thermal_capacitance.cpp
    src/devices/reactor_point_kinetics.cpp
    src/devices/heat_pipe.cpp
    src/devices/lumped_reactor_heat_pipe_blocks.cpp
    src/devices/two_phase_control_volume.cpp
    src/devices/immersed_reboiler.cpp
    src/devices/two_phase_flow_connection.cpp
    src/devices/two_stream_heat_exchanger.cpp
    src/model/boundary_program.cpp
    src/model/authoring_semantics.cpp
    src/model/component_description.cpp
    src/model/model_pack_description.cpp
    src/model/component_catalog.cpp
    src/model/document_io.cpp
    src/model/editor_layout.cpp
    src/model/engineering_input.cpp
    src/model/engineering_results.cpp
    src/model/minimal_compiler.cpp
    src/model/immersed_reboiler_source.cpp
    src/model/reactor_heat_pipe_source.cpp
    src/model/electrical_machine_source.cpp
    src/model/model_package.cpp
    src/model/source_validation.cpp
    src/physics/basic_heat_wall.cpp
    src/physics/homogeneous_flow.cpp
    src/physics/interfacial_heat.cpp
    src/physics/inventory.cpp
    src/physics/vessel_port.cpp
    src/physics/phase_change.cpp
    src/physics/phase_change_heat_transfer.cpp
    src/physics/regulating_valve.cpp
    src/physics/single_phase_heat_transfer.cpp
    src/runtime/async_text_writer.cpp
    src/runtime/committed_frame_queue.cpp
    src/runtime/committed_measurement_bus.cpp
    src/runtime/execution_control.cpp
    src/runtime/latest_engineering_frame_publisher.cpp
    src/runtime/latest_text_file_publisher.cpp
    src/runtime/operator_command_inbox.cpp
    src/runtime/operator_controls.cpp
    src/runtime/runtime_program.cpp
    src/runtime/runtime_program_compile.cpp
    src/runtime/simulation_runtime.cpp
    src/runtime/simulation_speed.cpp
    src/runtime/snapshot.cpp
    src/runtime/windows_scheduling.cpp
    src/seuif97_backend.cpp
    src/solver/assembly.cpp
    src/solver/equation_block.cpp
    src/solver/five_equation_network.cpp
    src/solver/klu_linear_solver.cpp
    src/solver/network_equation_assembly.cpp
    src/solver/static_condensation_solver.cpp
    src/thermo/coolprop_carbon_dioxide_backend.cpp
    src/thermo/coolprop_water_steam_backend.cpp
    src/thermo/helium_xenon_ideal_gas_backend.cpp
    src/thermo/property_package.cpp
    src/thermo/property_package_backend.cpp
    src/thermo/property_package_compiler.cpp
    src/thermo/seuif97_phase_backend.cpp
    src/thermo/property_backend.cpp
)
add_library(pts::core ALIAS pts_core)
add_dependencies(pts_core pts_model_ir_generated)

target_compile_features(pts_core PUBLIC cxx_std_20)
target_include_directories(pts_core PUBLIC include PRIVATE "${PTS_GENERATED_DIR}")
target_link_libraries(pts_core
    PUBLIC nlohmann_json::nlohmann_json
    PRIVATE bcrypt ws2_32 seuif97_c KLU flatbuffers::flatbuffers
)

add_library(pts_application STATIC
    src/application/signal_module.cpp
    src/application/model_execution_support.cpp
    src/application/model_initialize_service.cpp
    src/application/model_run_performance.cpp
    src/application/model_run_reporting.cpp
    src/application/model_run_service.cpp
    src/application/model_services.cpp
)
add_library(pts::application ALIAS pts_application)
target_compile_features(pts_application PUBLIC cxx_std_20)
target_include_directories(
    pts_application
    PUBLIC include
    PRIVATE src/application)
target_link_libraries(
    pts_application
    PUBLIC pts::core)

add_executable(sim-cli
    apps/sim_cli/application_adapter.cpp
    apps/sim_cli/main.cpp
)
target_compile_features(sim-cli PRIVATE cxx_std_20)
target_link_libraries(
    sim-cli
    PRIVATE pts::application CLI11::CLI11)

add_executable(pts-signal-module apps/signal_module/main.cpp)
target_compile_features(pts-signal-module PRIVATE cxx_std_20)
target_link_libraries(pts-signal-module PRIVATE pts::application CLI11::CLI11)

# FMI is a transport adapter, not another solver or a C++ ABI for pts_core.
add_library(pts_fmi2 SHARED src/integration/fmi2_adapter.cpp)
target_compile_features(pts_fmi2 PRIVATE cxx_std_20)
target_include_directories(pts_fmi2 PRIVATE third_party/fmi-2.0.5/include)
target_link_libraries(pts_fmi2 PRIVATE nlohmann_json::nlohmann_json bcrypt)
if(MSVC)
    set_property(TARGET pts_fmi2 PROPERTY MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
endif()

add_executable(pts-rt-benchmark apps/rt_benchmark/main.cpp)
target_compile_features(pts-rt-benchmark PRIVATE cxx_std_20)
target_link_libraries(pts-rt-benchmark PRIVATE pts::core CLI11::CLI11)

add_executable(
    pts-property-acceptance
    apps/property_acceptance/main.cpp
)
target_compile_features(pts-property-acceptance PRIVATE cxx_std_20)
target_link_libraries(
    pts-property-acceptance
    PRIVATE pts::core CLI11::CLI11
)

add_executable(
    pts-property-fast-engineering
    apps/property_fast_engineering/main.cpp
)
target_compile_features(pts-property-fast-engineering PRIVATE cxx_std_20)
target_link_libraries(
    pts-property-fast-engineering
    PRIVATE pts::core CLI11::CLI11
)

add_executable(
    pts-property-package-compiler
    apps/property_package_compiler/main.cpp
)
target_compile_features(pts-property-package-compiler PRIVATE cxx_std_20)
target_link_libraries(
    pts-property-package-compiler
    PRIVATE pts::core CLI11::CLI11
)

function(pts_copy_klu_runtime target)
    foreach(dependency IN ITEMS SuiteSparseConfig AMD COLAMD BTF KLU)
        add_custom_command(TARGET ${target} POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:${dependency}>
                $<TARGET_FILE_DIR:${target}>
        )
    endforeach()
endfunction()

pts_copy_klu_runtime(sim-cli)
pts_copy_klu_runtime(pts-signal-module)
pts_copy_klu_runtime(pts-rt-benchmark)
set(PTS_OWN_TARGETS
    pts_core
    pts_application
    sim-cli
    pts-signal-module
    pts_fmi2
    pts-rt-benchmark
    pts-property-acceptance
    pts-property-fast-engineering
    pts-property-package-compiler

    pts-p16
    pts-order-cli
)
find_package(Python3 3.12 COMPONENTS Interpreter REQUIRED)
set(STUDY_DIR "${CMAKE_SOURCE_DIR}/docs/papers/pts-hybrid-kernel")
add_executable(pts-p16 "${STUDY_DIR}/prototype/reproduction/p16.cpp")
target_link_libraries(pts-p16 PRIVATE pts::core)
pts_copy_klu_runtime(pts-p16)

# Compare the timing of the phase update without changing the production solver.
set(ORDER_SCRIPT "${STUDY_DIR}/transient/reproduction/order.py")
set(ORDER_SOURCE "${PTS_GENERATED_DIR}/endpoint.cpp")
add_custom_command(OUTPUT "${ORDER_SOURCE}"
    COMMAND "${Python3_EXECUTABLE}" -B "${ORDER_SCRIPT}" --generate "${ORDER_SOURCE}"
    DEPENDS "${ORDER_SCRIPT}" src/solver/five_equation_network.cpp
    VERBATIM)
add_executable(pts-order-cli EXCLUDE_FROM_ALL
    apps/sim_cli/application_adapter.cpp apps/sim_cli/main.cpp "${ORDER_SOURCE}")
target_include_directories(pts-order-cli PRIVATE src/solver)
target_link_libraries(pts-order-cli PRIVATE pts::application CLI11::CLI11)
pts_copy_klu_runtime(pts-order-cli)

foreach(target IN LISTS PTS_OWN_TARGETS)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /WX /permissive- /utf-8)
        target_compile_definitions(${target} PRIVATE NOMINMAX WIN32_LEAN_AND_MEAN)
    endif()
endforeach()


enable_testing()
add_test(NAME cli.help COMMAND sim-cli --help)
add_test(NAME study.references COMMAND "${Python3_EXECUTABLE}" -B
    "${STUDY_DIR}/prototype/reproduction/host.py" --files)
