------------------------- MODULE EnvMapPanel --------------------------
\* Concrete panel for EnvMap.tla.
\* Five columns with a query gap (column 2) and a reference gap (column 4):
\*   col:    1      2      3      4      5
\*   ref:    M      R      V      -      K
\*   query:  M      -      V      K      K
\* Emitted: (0,0), (2,1), (3,3) - the gaps advance only one counter, and the
\* last pair (3,3) skips query position 2. RefLen 4, QueryLen 4.
EXTENDS Naturals, Sequences

Columns == << <<"M", "M">>, <<"R", "-">>, <<"V", "V">>,
             <<"-", "K">>, <<"K", "K">> >>
RefLen == 4
QueryLen == 4

VARIABLE consumed, rpos, qpos, emitted

INSTANCE EnvMap WITH
    Columns <- Columns,
    RefLen <- RefLen,
    QueryLen <- QueryLen,
    consumed <- consumed,
    rpos <- rpos,
    qpos <- qpos,
    emitted <- emitted
=======================================================================
