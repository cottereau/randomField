# All the correlation models x all the marginals, see check_models.f90
file(REMOVE_RECURSE ${WORK})
file(MAKE_DIRECTORY ${WORK})
execute_process(COMMAND ${CHECK} prepare ${NDIM} WORKING_DIRECTORY ${WORK} RESULT_VARIABLE res)
if(NOT res EQUAL 0)
  message(FATAL_ERROR "check_models prepare failed: ${res}")
endif()
execute_process(COMMAND ${MPIEXEC} ${NPFLAG} ${NP} ${EXE} WORKING_DIRECTORY ${WORK}
                RESULT_VARIABLE res OUTPUT_FILE randomField.log)
if(NOT res EQUAL 0)
  message(FATAL_ERROR "randomField failed: ${res}, see ${WORK}/randomField.log")
endif()
execute_process(COMMAND ${CHECK} check ${NDIM} WORKING_DIRECTORY ${WORK} RESULT_VARIABLE res)
if(NOT res EQUAL 0)
  message(FATAL_ERROR "check_models failed: ${res}")
endif()
# In 2D the grid has 200 intervals, which used to be an endless loop in statistics
execute_process(COMMAND ${STAT} WORKING_DIRECTORY ${WORK} INPUT_FILE stat_input TIMEOUT 60
                RESULT_VARIABLE res OUTPUT_FILE statistics.log)
if(NOT res EQUAL 0)
  message(FATAL_ERROR "statistics failed: ${res}")
endif()
file(REMOVE_RECURSE ${WORK}/results)
