# Write a C source defining `const char <NAME>[]` with the text of INPUT.
# Usage: cmake -DINPUT=<file> -DOUTPUT=<file.c> -DNAME=<symbol> -P embed_text.cmake
file(READ "${INPUT}" text)
string(REPLACE "\\" "\\\\" text "${text}")
string(REPLACE "\"" "\\\"" text "${text}")
string(REPLACE "\n" "\\n\"\n\"" text "${text}")
file(WRITE "${OUTPUT}.tmp"
     "/* Generated from ${INPUT}: do not edit */\n"
     "const char ${NAME}[] =\n\"${text}\";\n")
# rewrite only on change, so that dependents are not rebuilt needlessly
file(COPY_FILE "${OUTPUT}.tmp" "${OUTPUT}" ONLY_IF_DIFFERENT)
file(REMOVE "${OUTPUT}.tmp")
