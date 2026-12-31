# Generates the field of tests/example and checks it with check_field
file(REMOVE_RECURSE ${WORK})
file(COPY ${INPUTS}/ DESTINATION ${WORK})
execute_process(COMMAND ${MPIEXEC} ${NPFLAG} ${NP} ${EXE} WORKING_DIRECTORY ${WORK}
                RESULT_VARIABLE res OUTPUT_VARIABLE log)
if(NOT res EQUAL 0)
  message(FATAL_ERROR "randomField failed: ${res}\n${log}")
endif()
# "-> FFT <rank>" is written once by each process
string(REGEX MATCHALL "-> FFT +[0-9]+" ranks "${log}")
list(REMOVE_DUPLICATES ranks)
list(LENGTH ranks n)
if(NOT n EQUAL NP)
  message(FATAL_ERROR "${n} processes ran instead of ${NP}")
endif()
execute_process(COMMAND ${CHECK} results/h5/example.h5 WORKING_DIRECTORY ${WORK} RESULT_VARIABLE res)
if(NOT res EQUAL 0)
  message(FATAL_ERROR "check_field failed: ${res}")
endif()
# corrL is 10 in the three directions
execute_process(COMMAND ${STAT} WORKING_DIRECTORY ${WORK} INPUT_FILE stat_input TIMEOUT 60
                RESULT_VARIABLE res OUTPUT_VARIABLE log)
if(NOT res EQUAL 0 OR NOT log MATCHES "corrL .OUT. *= +(9|10)[.][0-9]+ +(9|10)[.][0-9]+ +(9|10)[.]")
  message(FATAL_ERROR "statistics failed: ${res}\n${log}")
endif()
