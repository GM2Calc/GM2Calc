#!/bin/sh

# Regression test of the output of gm2calc.x: the output for the
# example input files in all output formats is compared to reference
# files in reference_output/.
#
# Text must agree exactly.  Numbers are compared with a relative
# tolerance plus one unit in the last printed digit, to allow for
# rounding differences between platforms and compilers.
#
# After an intended change of the output, the reference files can be
# updated with
#
#   GM2CALC=<build>/bin/gm2calc.x UPDATE_REFERENCE=1 test/test_gm2calc_output.sh

BASEDIR=$(dirname $0)
REFDIR="${BASEDIR}/reference_output"
GM2CALC=${GM2CALC:-bin/gm2calc.x}
UPDATE_REFERENCE=${UPDATE_REFERENCE:-0}

if test ! -x "${GM2CALC}"; then
    echo "Warning: GM2Calc not executable: \"${GM2CALC}\"; skipping test"
    exit
fi

# maximum relative deviation of numbers
rel_tol=1e-6

errors=0
passes=0

# runs GM2Calc with input file $2 (format $1), whose GM2CalcConfig
# block is replaced by the entries $3
run_with_config() {
    { awk '/^[Bb]lock/ { skip = (toupper($2) == "GM2CALCCONFIG") } !skip' "$2"
      printf "Block GM2CalcConfig\n$3"; } | ${GM2CALC} --$1-input-file=-
}

# compares the output file $1 with the reference file $2; prints the
# differences and returns 1 if they do not agree
compare_output() {
    awk -v ref="$2" -v rel_tol="${rel_tol}" '
        function is_number(s) {
            return s ~ /^[-+]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?$/
        }
        function abs(x) { return x < 0 ? -x : x }
        function max(x, y) { return x > y ? x : y }
        # unit in the last printed digit of the number s
        function ulp(s,    m, e, d) {
            m = s; e = 0; d = 0
            if (match(m, /[eE][-+]?[0-9]+$/)) {
                e = substr(m, RSTART + 1) + 0
                m = substr(m, 1, RSTART - 1)
            }
            if (index(m, ".") > 0) {
                d = length(m) - index(m, ".")
            }
            return 10^(e - d)
        }
        # splits field f into prefix "(", number and suffix "%" or ")"
        function split_field(f, parts) {
            parts["pre"] = ""; parts["post"] = ""
            if (f ~ /^\(/) { parts["pre"] = "("; f = substr(f, 2) }
            if (match(f, /[%)]+$/)) {
                parts["post"] = substr(f, RSTART)
                f = substr(f, 1, RSTART - 1)
            }
            parts["num"] = f
        }
        function fields_agree(a, b,    pa, pb, x, y) {
            if (a == b) return 1
            split_field(a, pa); split_field(b, pb)
            if (pa["pre"] != pb["pre"] || pa["post"] != pb["post"]) return 0
            if (!is_number(pa["num"]) || !is_number(pb["num"])) return 0
            x = pa["num"] + 0; y = pb["num"] + 0
            return abs(x - y) <= rel_tol * max(abs(x), abs(y)) + max(ulp(pa["num"]), ulp(pb["num"]))
        }
        function report(msg) {
            if (++ndiff <= 10) print msg
        }
        {
            sub(/\r$/, "")   # ignore Windows line endings
            if ((getline expected < ref) <= 0) {
                report("line " NR ": unexpected line: " $0)
                next
            }
            sub(/\r$/, "", expected)
            if ($0 == expected) next
            n = split($0, got_f); m = split(expected, exp_f)
            ok = (n == m)
            for (i = 1; ok && i <= n; i++) {
                ok = fields_agree(got_f[i], exp_f[i])
            }
            if (!ok) {
                report("line " NR ":\n  expected: " expected "\n  got:      " $0)
            }
        }
        END {
            while ((getline expected < ref) > 0) {
                report("missing line: " expected)
            }
            exit ndiff > 0
        }' "$1"
}

# $1: input format, $2: input file, $3: GM2CalcConfig entries,
# $4: name of the reference file
test_output() {
    printf "%s" "test_output $4"

    local out status
    out=$(run_with_config "$1" "$2" "$3" 2>&1)
    status=$?

    if [ "${UPDATE_REFERENCE}" -eq 1 ]; then
        printf "%s\n" "${out}" > "${REFDIR}/$4"
        printf "%s\n" " [UPDATED]"
        return
    fi

    local tmp diff
    tmp=$(mktemp)
    printf "%s\n" "${out}" > "${tmp}"
    diff=$(compare_output "${tmp}" "${REFDIR}/$4")
    local cmp_status=$?
    rm -f "${tmp}"

    if [ ${status} -eq 0 ] && [ ${cmp_status} -eq 0 ]; then
        printf "%s\n" " [OK]"
        passes=$(expr $passes + 1)
    else
        printf "%s\n%s\n" " [FAIL] (exit code ${status})" "${diff}"
        errors=$(expr $errors + 1)
    fi
}

for input in gm2calc:example.gm2 slha:example.slha thdm:example.thdm; do
    format=${input%%:*}
    file="${BASEDIR}/../input/${input#*:}"
    test_output "${format}" "${file}" " 0 0\n 5 0\n" "${format}_minimal.out"
    test_output "${format}" "${file}" " 0 0\n 5 1\n" "${format}_minimal_uncertainty.out"
    test_output "${format}" "${file}" " 0 1\n" "${format}_detailed.out"
    test_output "${format}" "${file}" " 0 2\n 5 1\n" "${format}_nmssmtools.out"
    test_output "${format}" "${file}" " 0 3\n 5 1\n" "${format}_spheno.out"
    test_output "${format}" "${file}" " 0 4\n 5 1\n" "${format}_gm2calc.out"
done

[ "${UPDATE_REFERENCE}" -eq 1 ] && exit 0

count=$(expr $errors + $passes)

if [ $errors -eq 0 ] ; then
    echo "Test result: OK [${passes}/${count}]"
else
    echo "Test result: FAIL [${passes}/${count}]"
fi

exit ${errors}
