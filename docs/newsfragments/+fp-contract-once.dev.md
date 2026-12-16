Potential libraries whose compile arguments already carry the contraction-off
list compile with that list once.
Engine targets that take pot_spec receive the same list from that dependency.
CMake neighbour objects keep one copy of the list: the source property when a
full build set it, and the target options when it did not.
Library, CLI and crate behaviour are unchanged.
