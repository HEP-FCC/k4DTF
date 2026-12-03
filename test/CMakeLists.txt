find_package(Catch2 3 QUIET)
find_package(Python3 COMPONENTS Interpreter QUIET)

if(NOT Catch2_FOUND)
  message(STATUS "Catch2 not found — skipping C++ unit tests (set Catch2_DIR or install Catch2 >= 3)")
else()
  include(Catch)

  add_executable(test_k4DTF test_core.cpp test_toy.cpp test_input.cpp)
  target_include_directories(test_k4DTF PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(test_k4DTF
    PRIVATE
      k4DTF::k4DTF
      k4DTF::k4DTFFCCAnalyses
      Catch2::Catch2WithMain
  )

  catch_discover_tests(test_k4DTF)
endif()

# ---------------------------------------------------------------------------
# Python: k4dtf_pulls.py statistics
# ---------------------------------------------------------------------------
if(NOT Python3_FOUND)
  message(STATUS "Python3 not found — skipping test_pulls")
else()
  add_test(NAME test_pulls
    COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/test_pulls.py
  )  
endif()
