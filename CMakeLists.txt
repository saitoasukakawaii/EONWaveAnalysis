cmake_minimum_required(VERSION 3.16)
project(EONWaveAnalysis VERSION 0.21.0 LANGUAGES CXX)
add_library(WaveAnalysis src/wave.cpp src/network.cpp src/pulse.cpp src/events.cpp src/impedance.cpp src/alastruey.cpp src/tracking.cpp src/valve.cpp src/periodic.cpp src/transient.cpp src/heart.cpp src/lesion.cpp src/stenosis.cpp)
target_sources(WaveAnalysis PRIVATE src/nonlinear.cpp src/rcr_tracking.cpp src/dispersive.cpp src/inverse.cpp src/pair.cpp src/sparse.cpp src/storage.cpp)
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
install(TARGETS WaveAnalysis eon-wave eon-pwdb eon-track eon-periodic eon-heart eon-lesion eon-infer EXPORT EONWaveAnalysisTargets)
install(DIRECTORY include/ DESTINATION include)
install(EXPORT EONWaveAnalysisTargets NAMESPACE EON:: FILE EONWaveAnalysisConfig.cmake
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/EONWaveAnalysis)
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    include(CTest)
    if(BUILD_TESTING)
        add_executable(wave-tests tests/wave.cpp)
        target_link_libraries(wave-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME analytical COMMAND wave-tests)
        add_executable(stenosis-tests tests/stenosis.cpp)
        target_link_libraries(stenosis-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME stenosis COMMAND stenosis-tests)
        add_executable(pulse-tests tests/pulse.cpp)
        target_link_libraries(pulse-tests PRIVATE EON::WaveAnalysis)
        add_test(NAME single_cycle COMMAND pulse-tests)
        find_package(Python3 COMPONENTS Interpreter)
        if(Python3_Interpreter_FOUND)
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
            add_test(NAME pwdb_adapter COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/pwdb_cli.py
                     $<TARGET_FILE:eon-wave>)
            add_test(NAME pipeline COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/pipeline.py
                     $<TARGET_FILE:eon-wave>)
        endif()
    endif()
endif()
