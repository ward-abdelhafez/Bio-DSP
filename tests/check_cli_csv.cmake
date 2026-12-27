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
