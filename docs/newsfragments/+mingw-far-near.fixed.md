The MinGW build compiles again.
`windows.h` defines `far` and `near` as empty macros, and those definitions are dropped after each include.
The open-axes helper also names its farthest-axis index `farthest`.
