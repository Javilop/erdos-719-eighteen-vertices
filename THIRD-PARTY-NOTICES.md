# Sources and scope

The article cites Erdős's formulation of the problem of Erdős and Sauer and the link reduction by C. Davis and contributors. The earlier results used in Theorem 1 are listed with fixed revisions in the [README](README.md).

The cyclic lower bound and binary Steiner quadruple system are classical. The incidence bookkeeping and parts of the checking code adapt Javi Lopez's [seventeen-point calculations](https://github.com/Javilop/erdos-719-seventeen-vertices/tree/ed187f2bf4c99ca72d9026d00aef84598599d596). That work uses the same MIT license for the original code and CC BY 4.0 for the text and data.

HiGHS through SciPy was used to find multipliers for the inequalities. The proof checker needs only integer arithmetic and the Python standard library. The repository distributes no solver.
