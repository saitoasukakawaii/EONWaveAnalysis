cmake_minimum_required(VERSION 3.16)
project(EONWaveAnalysis VERSION 0.21.0 LANGUAGES CXX)
add_library(WaveAnalysis src/wave.cpp src/network.cpp src/pulse.cpp src/events.cpp src/impedance.cpp src/alastruey.cpp src/tracking.cpp src/valve.cpp src/periodic.cpp src/transient.cpp src/heart.cpp src/lesion.cpp src/stenosis.cpp)
target_sources(WaveAnalysis PRIVATE src/graph.cpp src/nonlinear.cpp src/rcr_tracking.cpp src/dispersive.cpp src/inverse.cpp src/pair.cpp src/sparse.cpp src/storage.cpp)
target_sources(WaveAnalysis PRIVATE src/shear.cpp src/harmonic_cycle.cpp src/orifice.cpp src/pressure_pair.cpp
                                    src/rectangular.cpp src/second_order.cpp src/third_order.cpp src/opening.cpp src/opening_law.cpp
                                    src/separation.cpp src/load.cpp src/fiducials.cpp src/pwdb.cpp src/wall.cpp
                                    src/observation.cpp src/observation_clock.cpp src/harmonic_balance.cpp)
add_library(EON::WaveAnalysis ALIAS WaveAnalysis)
target_compile_features(WaveAnalysis PUBLIC cxx_std_20)
target_include_directories(WaveAnalysis PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>)
add_executable(eon-lesion src/lesion_cli.cpp)
target_link_libraries(eon-lesion PRIVATE EON::WaveAnalysis)
add_executable(eon-heart src/heart_cli.cpp)
if(MINGW)
    target_link_options(eon-heart PRIVATE -municode)
endif()
target_link_libraries(eon-heart PRIVATE EON::WaveAnalysis)
add_executable(eon-periodic src/cycle.cpp)
target_link_libraries(eon-periodic PRIVATE EON::WaveAnalysis)
add_executable(eon-graph src/graph_cli.cpp)
target_link_libraries(eon-graph PRIVATE EON::WaveAnalysis)
add_executable(eon-infer src/infer.cpp)
target_link_libraries(eon-infer PRIVATE EON::WaveAnalysis)
add_executable(eon-track src/track.cpp)
target_link_libraries(eon-track PRIVATE EON::WaveAnalysis)
add_executable(eon-wave src/main.cpp)
target_compile_definitions(eon-wave PRIVATE EONWAVE_VERSION="${PROJECT_VERSION}")
target_link_libraries(eon-wave PRIVATE EON::WaveAnalysis)
add_executable(eon-pwdb src/batch.cpp)
target_link_libraries(eon-pwdb PRIVATE EON::WaveAnalysis)
if(MSVC)
    target_compile_options(eon-wave PRIVATE /utf-8)
endif()
include(GNUInstallDirs)
install(TARGETS WaveAnalysis eon-wave eon-pwdb eon-track eon-periodic eon-graph eon-heart eon-lesion eon-infer EXPORT EONWaveAnalysisTargets)
install(DIRECTORY include/ DESTINATION include)
install(EXPORT EONWaveAnalysisTargets NAMESPACE EON:: FILE EONWaveAnalysisConfig.cmake
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/EONWaveAnalysis)
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    include(CTest)
    if(BUILD_TESTING)
        add_executable(public-api-tests tests/install/consumer.cpp)
        target_link_libraries(public-api-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME public_api COMMAND public-api-tests)
        add_executable(separation-tests tests/separation.cpp)
        target_link_libraries(separation-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME dispersive_separation COMMAND separation-tests)
        add_executable(wall-tests tests/wall.cpp)
        target_link_libraries(wall-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME pressure_area_wall COMMAND wall-tests)
        add_executable(womersley-tests tests/womersley.cpp)
        target_link_libraries(womersley-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME womersley COMMAND womersley-tests)
        add_executable(rectangular-tests tests/rectangular.cpp)
        target_link_libraries(rectangular-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME rectangular_duct COMMAND rectangular-tests)
        add_executable(opening-law-tests tests/opening_law.cpp)
        target_link_libraries(opening-law-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME opening_law COMMAND opening-law-tests)
        add_executable(operating-tests tests/operating.cpp)
        target_link_libraries(operating-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME operating_wall_rcr COMMAND operating-tests)
        add_executable(second-order-tests tests/second_order.cpp)
        target_link_libraries(second-order-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME periodic_second_order COMMAND second-order-tests)
        add_executable(third-order-tests tests/third_order.cpp)
        target_link_libraries(third-order-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME periodic_third_order COMMAND third-order-tests)
        add_executable(harmonic-balance-tests tests/harmonic_balance.cpp)
        target_link_libraries(harmonic-balance-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME harmonic_balance COMMAND harmonic-balance-tests)
        add_executable(observation-tests tests/observation.cpp)
        target_link_libraries(observation-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME observation_clock COMMAND observation-tests)
        add_executable(graph-tests tests/graph.cpp)
        target_link_libraries(graph-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME harmonic_graph COMMAND graph-tests)
        add_executable(harmonic-cycle-tests tests/harmonic_cycle.cpp)
        target_link_libraries(harmonic-cycle-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME harmonic_graph_cycle COMMAND harmonic-cycle-tests)
        add_executable(orifice-tests tests/orifice.cpp)
        target_link_libraries(orifice-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME harmonic_graph_orifice COMMAND orifice-tests)
        add_executable(taper-tests tests/taper.cpp)
        target_link_libraries(taper-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME harmonic_graph_taper COMMAND taper-tests
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/wuzhu2023/carotid.csv")
        add_executable(graph-time-tests tests/graph_time.cpp)
        target_link_libraries(graph-time-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME harmonic_graph_9 COMMAND graph-time-tests
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/graph9" 9)
        add_test(NAME harmonic_graph_55 COMMAND graph-time-tests
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/alastruey2009" 55)
        add_executable(wave-tests tests/wave.cpp)
        target_link_libraries(wave-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME analytical COMMAND wave-tests)
        add_executable(spectral-tests tests/spectral.cpp)
        target_link_libraries(spectral-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME high_harmonics COMMAND spectral-tests)
        add_executable(stenosis-tests tests/stenosis.cpp)
        target_link_libraries(stenosis-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME stenosis COMMAND stenosis-tests)
        add_executable(pulse-tests tests/pulse.cpp)
        target_link_libraries(pulse-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME single_cycle COMMAND pulse-tests)
        add_executable(pwdb-tests tests/pwdb.cpp)
        target_link_libraries(pwdb-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME pwdb_history COMMAND pwdb-tests)
        find_package(Python3 COMPONENTS Interpreter)
        if(Python3_Interpreter_FOUND)
            add_test(NAME graph_cli COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/graph_cli.py
                     $<TARGET_FILE:eon-graph>)
            add_test(NAME graph_steps COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/graph_steps.py
                     $<TARGET_FILE:eon-graph>)
            add_test(NAME opening_graph COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_ale_graph.py
                     $<TARGET_FILE:eon-graph>)
            add_test(NAME opening_end_effects COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_ale_openings.py
                     $<TARGET_FILE:eon-graph>)
            add_test(NAME harmonic_graph_native9 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_graph9.py
                     $<TARGET_FILE:eon-graph>)
            add_test(NAME harmonic_graph_membrane COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_pair_modes.py
                     $<TARGET_FILE:eon-graph>)
            add_test(NAME harmonic_graph_openings COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_paired.py
                     $<TARGET_FILE:eon-graph>)
            add_test(NAME operating_replay COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/operating.py
                     $<TARGET_FILE:eon-periodic> $<TARGET_FILE:eon-infer>)
            add_test(NAME operating_native9 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_operating9.py
                     $<TARGET_FILE:eon-periodic>)
            add_test(NAME periodic_jcj9 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_jcj9.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME cubic_benchmarks COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_cubic.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME cubic_shooting COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/audit_cubic.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME voigt_tube COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_voigt_tube.py
                     $<TARGET_FILE:eon-periodic> --check)
            set_tests_properties(cubic_shooting voigt_tube PROPERTIES SKIP_RETURN_CODE 77)
            add_test(NAME periodic_sites COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/periodic_sites.py
                     $<TARGET_FILE:eon-periodic>)
            add_test(NAME periodic_drive COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/third_order.py
                     $<TARGET_FILE:eon-periodic>)
            add_test(NAME harmonic_balance_cli COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/harmonic_balance.py
                     $<TARGET_FILE:eon-periodic>)
            add_test(NAME balance_collocation COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/audit_balance.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME balance_tube COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_balance_tube.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME balance_silicone37 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_balance37.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME balance_adan56 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_balance56.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME balance_tail COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_balance_tail.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME balance_elastic COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_balance_elastic.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME balance_jcj9 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_balance9.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME observation_cli COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/observation.py
                     $<TARGET_FILE:eon-periodic>)
            add_test(NAME nonlinear_voigt37 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_voigt37.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME voigt37_spectra COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_voigt_spectra.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME boileau37_measurements COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_boileau37.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME adan56_benchmark COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_adan56.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME elastic_3d_benchmark COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_elastic.py
                     $<TARGET_FILE:eon-periodic> --check)
            add_test(NAME elastic_clock COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/audit_elastic_clock.py)
            add_test(NAME single_pulse_benchmark COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_single_pulse.py
                     $<TARGET_FILE:eon-track> --check)
            add_test(NAME wall_shear COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/shear.py
                     $<TARGET_FILE:eon-wave>)
            add_test(NAME wall_fit_cli COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/wall.py
                     $<TARGET_FILE:eon-wave> $<TARGET_FILE:eon-pwdb>)
            add_test(NAME elastic_wall_records COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_wall_controls.py
                     $<TARGET_FILE:eon-wave> --check)
            add_test(NAME pwdb_paths COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/pwdb_paths.py)
            add_test(NAME pwdb_path_cli COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/pwdb_path_cli.py
                     $<TARGET_FILE:eon-pwdb>)
            add_test(NAME pwdb_transit COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/pwdb_transit.py)
            set_tests_properties(pwdb_paths pwdb_transit PROPERTIES SKIP_RETURN_CODE 77)
            add_test(NAME separation_cli COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/separation.py
                     $<TARGET_FILE:eon-wave> $<TARGET_FILE:eon-periodic>)
            add_test(NAME separation_outlet COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_ac_boundary.py
                     $<TARGET_FILE:eon-wave> --check)
            add_test(NAME separation_observations COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_separation.py
                     $<TARGET_FILE:eon-periodic> $<TARGET_FILE:eon-wave> --check)
            set_tests_properties(separation_observations voigt37_spectra balance_collocation balance_tube
                balance_silicone37 balance_tail PROPERTIES SKIP_RETURN_CODE 77
                ENVIRONMENT "OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
            add_test(NAME pressure_pair COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/pressure_pair.py
                     $<TARGET_FILE:eon-wave>)
            add_test(NAME opening_balance COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/ale_ledger.py)
            add_test(NAME opening_cli COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/opening.py
                     $<TARGET_FILE:eon-wave>)
            add_test(NAME opening_spectrum COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_ale_spectrum.py
                     $<TARGET_FILE:eon-wave>)
            add_test(NAME opening_scores COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/summarize_ale_graph.py)
            add_test(NAME opening_order COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_ale_order.py)
            add_test(NAME opening_local COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_ale_local.py)
            add_test(NAME opening_law_replay COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_ale_law.py
                     $<TARGET_FILE:eon-wave>)
            add_test(NAME opening_weights COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_ale_weights.py)
            add_test(NAME opening_refinement COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_ale_refinement.py --late)
            add_test(NAME moving_volume COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/moving_volume.py)
            set_tests_properties(moving_volume PROPERTIES SKIP_RETURN_CODE 77)
            add_test(NAME native_shear_replay COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_shear.py
                     $<TARGET_FILE:eon-wave>)
            add_test(NAME womersley_network COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/womersley.py
                     $<TARGET_FILE:eon-periodic> $<TARGET_FILE:eon-track> $<TARGET_FILE:eon-infer>)
            add_test(NAME womersley_networks_37_55 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_womersley.py
                     $<TARGET_FILE:eon-periodic>)
            add_test(NAME elastic_storage COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/storage.py
                     $<TARGET_FILE:eon-wave>)
            add_test(NAME nonlinear_refinement COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/refine.py
                     $<TARGET_FILE:eon-infer> $<TARGET_FILE:eon-periodic>)
            add_test(NAME sparse_outlets COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/sparse.py
                     $<TARGET_FILE:eon-infer> $<TARGET_FILE:eon-periodic>)
            add_test(NAME pair_outlets COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/pair.py
                     $<TARGET_FILE:eon-infer> $<TARGET_FILE:eon-periodic>)
            add_test(NAME inverse_outlet COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/inverse.py
                     $<TARGET_FILE:eon-infer> $<TARGET_FILE:eon-periodic>)
            add_test(NAME nonlinear_separation COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/nonlinear.py
                     $<TARGET_FILE:eon-wave>)
            add_test(NAME local_speed_55 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/validate_speed.py
                     $<TARGET_FILE:eon-periodic> $<TARGET_FILE:eon-wave>)
            add_test(NAME stenosis_cli COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/stenosis_cli.py
                     $<TARGET_FILE:eon-heart> $<TARGET_FILE:eon-lesion>)
            add_test(NAME lesion COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/lesion.py
                     $<TARGET_FILE:eon-lesion> $<TARGET_FILE:eon-periodic>)
            add_test(NAME closed_heart COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/heart.py
                     $<TARGET_FILE:eon-heart>)
            add_test(NAME valve_wall COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/valve_wall.py
                     $<TARGET_FILE:eon-periodic> $<TARGET_FILE:eon-wave>)
            add_test(NAME periodic COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/periodic.py
                     $<TARGET_FILE:eon-periodic> $<TARGET_FILE:eon-wave>)
            add_test(NAME wave_tracking COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/tracking.py
                     $<TARGET_FILE:eon-track>)
            add_test(NAME reflections COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/reflections.py
                     $<TARGET_FILE:eon-track>)
            add_test(NAME rcr_tracking COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/rcr_tracking.py
                     $<TARGET_FILE:eon-track>)
            add_test(NAME dispersive_tracking COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/dispersive.py
                     $<TARGET_FILE:eon-track>)
            add_test(NAME combined COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/combined.py
                     $<TARGET_FILE:eon-wave>)
            add_test(NAME impedance_network COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/network.py
                     $<TARGET_FILE:eon-wave>)
            add_test(NAME cohort COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/cohort.py
                     $<TARGET_FILE:eon-pwdb>)
            add_test(NAME pwdb_landmarks COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/pwdb_landmarks.py
                     $<TARGET_FILE:eon-pwdb>)
            add_test(NAME pwdb_adapter COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/pwdb_cli.py
                     $<TARGET_FILE:eon-wave>)
            add_test(NAME pipeline COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/pipeline.py
                     $<TARGET_FILE:eon-wave>)
        endif()
    endif()
endif()
