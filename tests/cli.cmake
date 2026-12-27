# Drive the real executable and verify both output streams.
set(pair "${CMAKE_CURRENT_LIST_DIR}/../examples/pair.faa")
set(states "${CMAKE_CURRENT_LIST_DIR}/../examples/pair.3di.fasta")

function(check_cli expected_code expected_out expected_err)
  execute_process(COMMAND "${CLI}" align ${ARGN} RESULT_VARIABLE code
    OUTPUT_VARIABLE out ERROR_VARIABLE err)
  if(NOT "${code}" STREQUAL "${expected_code}" OR NOT out STREQUAL expected_out OR NOT err MATCHES "${expected_err}")
    message(FATAL_ERROR "align ${ARGN} returned ${code} with stdout '${out}' and stderr '${err}'")
  endif()
endfunction()

check_cli(0 ">longer\nMKT\n>shorter\nM-T\n" "^score\t1\n$" "${pair}")
check_cli(0 ">longer\nMKT\n>shorter\nMT-\n" "^score\t1\n$" --3di "${states}" "${pair}")
check_cli(0 ">longer\nacd\n>shorter\nac-\n" "^score\t1\n$" "${pair}" --3di "${states}" --emit-3di)
check_cli(0 ">longer\nMKT\n>shorter\nM-T\n" "^score\t3.5\n$" --gap-open 0.5 "${pair}")
check_cli(2 "" "Usage" --emit-3di "${pair}")
check_cli(2 "" "Usage" --gap-open -1 "${pair}")
check_cli(2 "" "Usage" --match nan "${pair}")
check_cli(2 "" "Usage" --mismatch junk "${pair}")
check_cli(2 "" "Usage" "${pair}" "${pair}")

set(input "${CMAKE_CURRENT_BINARY_DIR}/test-pair.faa")
foreach(bad IN ITEMS "" ">a\nAK\n" ">a\nA\n>a\nK\n" ">a\nA\n>b\nB\n>c\nC\n"
    ">a\nA-\n>b\nB\n" "@a\nA\n+\n!\n@b\nB\n+\n!\n")
  file(WRITE "${input}" "${bad}")
  check_cli(1 "" ".+" "${input}")
endforeach()
file(WRITE "${input}" ">longer description\r\nM\r\nKT\r\n>other\r\nMT")
check_cli(0 ">longer\nMKT\n>other\nM-T\n" "^score\t1\n$" "${input}")
check_cli(1 "" "expected a 3Di record" --3di "${states}" "${input}")
file(WRITE "${input}" ">longer\nMKT\n>shorter\nM")
check_cli(1 "" "expected a 3Di record" --3di "${states}" "${input}")
