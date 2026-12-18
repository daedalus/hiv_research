------------------------ MODULE CigarWalkPanel -------------------------
\* Concrete panel for CigarWalk.tla: 10S 20M 5I 10M 2D 8M 5S with a 58 nt
\* read, so aligned query 43 + soft clips 15 = 58 (I4 non-vacuous) while the
\* two D bases advance only the reference counter.
EXTENDS Naturals, Sequences

OpsSeq == << <<10, "S">>, <<20, "M">>, <<5, "I">>, <<10, "M">>,
             <<2, "D">>, <<8, "M">>, <<5, "S">> >>
ReadLen == 58

VARIABLE i, qpos, rpos

INSTANCE CigarWalk WITH
    Ops <- OpsSeq,
    ReadLen <- ReadLen,
    i <- i,
    qpos <- qpos,
    rpos <- rpos
================================================================
