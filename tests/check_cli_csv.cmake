if(NOT CLI OR NOT WORKDIR)
  message(FATAL_ERROR "CLI and WORKDIR are required")
endif()

set(csv "${WORKDIR}/timestamp_value.csv")
file(WRITE "${csv}" "timestamp,value\n0.000,1.25\n0.004,-0.5\n0.008,0.75\n")

set(out "${WORKDIR}/timestamp_value_out.csv")
execute_process(
  COMMAND "${CLI}" notch --fs 250 --freq 50 --input "${csv}" --output "${out}"
  RESULT_VARIABLE rc
)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "CLI failed on timestamp,value CSV")
endif()

file(STRINGS "${out}" lines)
list(LENGTH lines n)
if(n LESS 4)
  message(FATAL_ERROR "expected header plus 3 samples, got ${n} lines")
endif()

# A timestamp-as-value bug would emit a near-zero first filtered sample from 0.000.
list(GET lines 1 first)
if(first GREATER -0.01 AND first LESS 0.01)
  message(FATAL_ERROR "CLI treated the timestamp column as the sample: ${first}")
endif()

set(trail "${WORKDIR}/trailing_comma.csv")
file(WRITE "${trail}" "0.0,1.5,\n0.1,-0.25,\n")
set(trail_out "${WORKDIR}/trailing_comma_out.csv")
execute_process(
  COMMAND "${CLI}" notch --fs 250 --freq 50 --input "${trail}" --output "${trail_out}"
  RESULT_VARIABLE trail_rc
  ERROR_VARIABLE trail_err
)
if(NOT trail_rc EQUAL 0)
  message(FATAL_ERROR "CLI dropped trailing-comma rows: ${trail_err}")
endif()
file(STRINGS "${trail_out}" trail_lines)
list(LENGTH trail_lines trail_n)
if(trail_n LESS 3)
  message(FATAL_ERROR "expected header plus 2 trailing-comma samples")
endif()

set(empty "${WORKDIR}/empty.csv")
file(WRITE "${empty}" "timestamp,value\n")
execute_process(
  COMMAND "${CLI}" notch --fs 250 --freq 50 --input "${empty}" --output "${WORKDIR}/empty_out.csv"
  RESULT_VARIABLE empty_rc
  ERROR_VARIABLE empty_err
)
if(empty_rc EQUAL 0)
  message(FATAL_ERROR "CLI accepted a CSV with no samples")
endif()
if(NOT empty_err MATCHES "no samples read")
  message(FATAL_ERROR "CLI did not report the empty CSV: ${empty_err}")
endif()
