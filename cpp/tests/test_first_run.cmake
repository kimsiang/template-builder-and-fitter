# Exercise the native tutorial in isolation, including repeat-run protection.
cmake_minimum_required(VERSION 3.16)
if(NOT WORK OR NOT IS_ABSOLUTE "${WORK}")
    message(FATAL_ERROR "Pass an absolute build directory in WORK")
endif()
string(RANDOM LENGTH 16 ALPHABET 0123456789abcdef id)
set(demo "${WORK}/first-run-${id}")

function(run expected program)
    execute_process(COMMAND "${program}" ${ARGN} RESULT_VARIABLE rc
                    OUTPUT_VARIABLE output ERROR_VARIABLE error TIMEOUT 60)
    if(NOT "${rc}" STREQUAL "${expected}")
        message(FATAL_ERROR "${program} returned ${rc}, expected ${expected}. ${error}")
    endif()
    # CMake 3.16 predates string(JSON). Ignore JSON output spacing.
    string(REGEX REPLACE "[ \t\r\n]" "" compact "${output}")
    set(result "${compact}" PARENT_SCOPE)
endfunction()

run(0 "${GENERATOR}" "${demo}")
file(GLOB traces "${demo}/calibration/*.csv")
list(LENGTH traces count)
if(NOT count EQUAL 200 OR NOT EXISTS "${demo}/raw/overlap.csv")
    message(FATAL_ERROR "Expected 200 calibration traces and one independent pair")
endif()
run(2 "${GENERATOR}" "${demo}")

run(0 "${BUILDER}" "${demo}/calibration" --negative --clip-min -1000 -o "${demo}/shape.csv")
if(NOT result MATCHES [=["accepted":200[,}]]=] OR NOT result MATCHES [=["points":8001[,}]]=])
    message(FATAL_ERROR "Unexpected calibration summary: ${result}")
endif()

run(0 "${FITTER}" "${demo}/raw/single.csv" --template "${demo}/shape.csv"
    --negative --peak-cutoff -100 --residual-cutoff 20 --max-pulses 4)
if(NOT result MATCHES [=["converged":true]=] OR NOT result MATCHES [=["ndof":125[,}]]=]
   OR NOT result MATCHES [=["times":\[35[.]186[0-9]*\]]=])
    message(FATAL_ERROR "Expected a single pulse near 35.19 samples. ${result}")
endif()

run(0 "${FITTER}" "${demo}/raw/overlap.csv" --template "${demo}/shape.csv"
    --negative --peak-cutoff -100 --residual-cutoff 20 --max-pulses 4 --diagnostics)
if(NOT result MATCHES [=["converged":true]=] OR NOT result MATCHES [=["ndof":123[,}]]=]
   OR NOT result MATCHES [=["times":\[34[.]259[0-9]*,39[.]468[0-9]*\]]=]
   OR NOT result MATCHES [=["covariance":\[]=])
    message(FATAL_ERROR "Expected the tutorial pair at 34.25984 and 39.46890 samples. ${result}")
endif()
file(REMOVE_RECURSE "${demo}")
