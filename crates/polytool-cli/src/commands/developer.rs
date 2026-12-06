//! Specifications of the "Developer tools" commands.

use crate::cli::spec::{
    option, positional, switch, CommandSpec, InputKind, OutputKind, COMMAND, EXIT_ANSWERED,
};

const GROUP: &str = "Developer tools";

pub(crate) const BKW: CommandSpec = CommandSpec {
    name: "bkw",
    group: GROUP,
    summary: "Exact BKW certificates, theorem proofs and limit-set decisions",
    description: "Certify stationary recurrences with rational polynomial coefficients and supplied seeds. Use bkw certify; the numerical bkw-scout remains evidence only.",
    subcommands: &[BKW_CERTIFY,BKW_EFFECTIVE,BKW_DOMINANCE],
    examples: &["polytool bkw certify --recurrence recurrence.json --json"],
    run: Some(crate::bkw_certify::cmd_bkw),
    ..COMMAND
};

const BKW_EFFECTIVE:CommandSpec=CommandSpec{
    name:"effective",
    summary:"Prove all-index real-rootedness by an exact dominant-pair sign grid",
    description:"Check a rational generating function N(t,z)/D(t,z), an optional exact open interval and target zero count. Automatic suppliers cover quadratic pairs, cubic single remainders, quartic pointwise domination with compact uniform fallback, and pair factorization or algebraic pair-product branches for orders five through eight. Newton degree laws handle residue classes and fractional ray phases. Recurrence input preserves every seed and exactly checks any removed zero or improper prefix. Every proof checks the complete interval by resultants, Sturm isolation and off-branch boxes, phase endpoints, the exact degree budget, exterior signs and every finite row below the cutoff. Unsupported geometry or a failed prefix/sufficient condition returns not_proved with exit 0; malformed input returns exit 2. --verify reconstructs every witness from the embedded request, using the recorded legacy supplier for old v1 certificates; Lean replay is not attempted.",
    input:InputKind::Json,output:OutputKind::JsonSwitch,
    flags:&[
        option("request","FILE","EffectiveBkwRequest JSON; - or omission reads stdin"),
        option("recurrence","FILE","Recurrence JSON with all seeds; choose this or --request"),
        option("candidate","N","Zero-based recurrence menu candidate; requires --recurrence"),
        switch("verify","Replay an EffectiveBkwReport from stdin"),
    ],
    examples:&["polytool bkw effective --request request.json --json","polytool bkw effective --recurrence recurrence.json --json","polytool bkw effective --verify --json < certificate.json"],
    exit_codes:&[(0,"proved, or a successful replay"),(1,"not_proved"),(2,"invalid input or failed replay")],
    see_also:&["bkw certify","recurrence prove"],
    ..COMMAND
};

const BKW_DOMINANCE: CommandSpec = CommandSpec {
    name: "dominance",
    summary: "Decide whether some nonreal x gives two or more dominant characteristic roots",
    description: "Read a characteristic polynomial P(x,t), monic in t (--characteristic: t-coefficients, ascending, each a polynomial in x), or a symbol D(x,z) with constant nonzero z^0 coefficient (--symbol, as in bkw-scout; P(x,t) = t^r D(x,1/t)). The question is the spectral half of a BKW argument: is there a nonreal x at which P(x,.) has two roots of maximal modulus counted with multiplicity? Exact prepasses (degree one, all roots zero, parameter-free input, every root repeated), the degree-gap theorem for A(t) - phi(x)B(t), and the constant-term cubic classification decide many inputs outright. Otherwise the answer is an existential quantifier-free real formula (coprime pencil in two variables, quadratic criterion, or first-order Schur-Cohn chains in (a, y, R) with x = a + i sqrt(y)); --smt2 writes it as SMT-LIB and --solver runs an external Z3 executable, replaying rational models exactly. A solver unsat is solver-backed, not a proof object. Amplitude and nondegeneracy conditions of BKW are not checked.",
    input: InputKind::None,
    output: OutputKind::JsonSwitch,
    flags: &[
        option("characteristic","TEXT","Semicolon-separated t-coefficients of P(x,t), ascending"),
        option("symbol","TEXT","Semicolon-separated z-coefficients of D(x,z), ascending"),
        option("compiler","NAME","Compiler once no exact decision applies").choices(&["automatic","radial","first-order"]).default("automatic"),
        option("max-terms","N","Term limit for intermediate polynomials").default("200000"),
        option("smt2","FILE","Write the SMT-LIB query to FILE"),
        option("solver","PATH","Z3 executable to decide the formula"),
        option("solver-seconds","N","Solver wall-clock limit in seconds").default("60"),
    ],
    examples: &["polytool bkw dominance --characteristic '1; -x; 1'", "polytool bkw dominance --symbol '1; -x; 1' --solver z3 --json"],
    exit_codes: &[(0,"exact decision or formula (with optional solver answer)"),(2,"invalid input"),(3,"term limit exceeded; no answer")],
    see_also: &["bkw certify","bkw-scout"],
    ..COMMAND
};

const BKW_CERTIFY: CommandSpec = CommandSpec {
    name: "certify",
    summary: "Decide sparse tie pencils, check the circle criterion, and search exact rows",
    description: "Read existing recurrence JSON with seeds. Reduce its generating function before BKW checks. Public standard quadratic product proofs run first. Exact Toeplitz circle nonnegativity gives proved: every row has simple real zeros and consecutive rows strictly interlace. The theorem source is circle criterion for Hessenberg Toeplitz symbols due to Per Alexandersson and sqrt-of-2, building on Shapiro–Štampach (arXiv:1702.00741), recorded in circle.provenance. Versioned Schmidt-Spitzer regions for standard Hessenberg tails of bandwidth at most 3 certify limit-spectrum geometry exactly; a real limit spectrum alone gives inconclusive because it does not imply real-rootedness of every row. conditional_on is reserved and always empty. The circle theorem can still give proved beyond the region bandwidth range. --verify replays an embedded certificate exactly and rejects stale verdicts.",
    input: InputKind::Json,
    output: OutputKind::JsonSwitch,
    flags: &[
        option("recurrence","FILE","Recurrence JSON, theorem report or representation menu; - reads stdin"),
        option("candidate","N","Zero-based representation-menu candidate"),
        option("max-index","N","Largest sequence index searched, inclusive").default("200").deprecated(&["max-row-index"]),
        option("max-pencil-degree","N","Degree cap for exact symbolic elimination").default("24"),
        option("radius","R","Positive rational circle radius to try first"),
        switch("verify","Replay a certification report from stdin"),
    ],
    examples: &["polytool bkw certify --recurrence recurrence.json --json", "polytool bkw certify --verify --json < certificate.json"],
    exit_codes: &[(0,"proved, or a successful replay"),(1,"refuted (a row with nonreal zeros)"),(2,"invalid input or failed replay"),(3,"inconclusive within --max-index and --max-pencil-degree")],
    see_also: &["bkw-scout","recurrence prove"],
    ..COMMAND
};

const BENCH_FORMATS: OutputKind = OutputKind::Formats {
    values: &["tsv", "json", "text"],
    default: "tsv",
};

const EXIT_BENCH: &[(i32, &str)] = &[
    (0, "finished"),
    (1, "a fixture, file or check failed"),
    (2, "usage error"),
];

pub(crate) const BENCH: CommandSpec = CommandSpec {
    name: "bench",
    group: GROUP,
    summary: "Run built-in timing suites",
    description: "Run built-in timing suites and print tab-separated results. Choose a \
suite with a subcommand; run `polytool help bench <subcommand>` for its options.",
    subcommands: &[
        BENCH_RECURRENCE_FIXTURES,
        BENCH_COMPARE,
        BENCH_INTERLACING,
        BENCH_REAL_ROOTEDNESS,
        BENCH_KERNELS,
    ],
    examples: &[
        "polytool bench interlacing --max-index 10",
        "polytool bench real-rootedness --quick",
        "polytool bench kernels --quick",
    ],
    exit_codes: EXIT_BENCH,
    run: Some(crate::cmd_bench),
    ..COMMAND
};

const BENCH_RECURRENCE_FIXTURES: CommandSpec = CommandSpec {
    name: "recurrence-fixtures",
    aliases: &["recurrence"],
    summary: "Time adaptive recurrence search on fixture rows",
    description: "Time the adaptive recurrence search on the fixture rows listed in the \
manifest.tsv of a fixture directory. The recurrence-search options of each fixture come \
from its manifest entry. JSON output includes adaptive counters and timing buckets.",
    output: BENCH_FORMATS,
    flags: &[
        option("base", "DIR", "Fixture directory containing manifest.tsv"),
        option("only", "TEXT", "Run only fixture slugs containing TEXT"),
        option("repeat", "N", "Repeat each fixture N times").positive().default("1"),
        switch(
            "no-modular-prefilter",
            "Disable the default modular recurrence prefilter",
        ),
        switch("summary", "Append fixture and category summaries to stdout"),
        switch(
            "parallelism-profile",
            "Add per-run candidate time shares and multimodular reduction statistics (JSON)",
        ),
        option("report", "FILE", "Write a Markdown benchmark report"),
        option(
            "jobs",
            "N",
            "Run N independent fixtures at a time (on N threads); results do not change",
        ).positive()
        .default("1"),
        switch(
            "concurrent-timing",
            "Allow --jobs above 1 (concurrent runs distort the timings)",
        ),
    ],
    details: "--jobs N runs N independent fixtures at a time on N threads (it overrides \
POLYTOOL_THREADS and must agree with an explicit --threads); the output order, recurrences, \
counters and candidate counts are those of --jobs 1. --jobs is the outer level: the candidate \
search inside a fixture shares the same N threads instead of adding more, so a run never uses \
more than N threads. Concurrent fixtures slow each other down, so --jobs above 1 needs \
--concurrent-timing, and --parallelism-profile needs --jobs 1. Without --jobs, --threads N \
parallelizes the search inside each fixture. The JSON output (`polytool.bench.recurrence-fixtures.v2`) \
records `jobs` and `threads`; `bench compare` refuses runs with different values.",
    examples: &[
        "polytool bench recurrence-fixtures --base fixtures --only eulerian --repeat 3",
        "polytool bench recurrence-fixtures --base fixtures --jobs 4 --concurrent-timing",
        "polytool bench recurrence-fixtures --base fixtures --format json > run.json",
    ],
    exit_codes: EXIT_BENCH,
    see_also: &["bench compare", "recurrence"],
    ..COMMAND
};

const BENCH_COMPARE: CommandSpec = CommandSpec {
    name: "compare",
    summary: "Compare two recurrence-fixture JSON benchmark runs",
    description: "Compare two JSON runs written by `bench recurrence-fixtures --format \
json` and show the worst regressions of the second run relative to the first.",
    output: BENCH_FORMATS,
    flags: &[option("top", "N", "Number of worst regressions to show").default("10")],
    positionals: &[
        positional("OLD", "Earlier benchmark run (JSON)"),
        positional("NEW", "Later benchmark run (JSON)"),
    ],
    examples: &["polytool bench compare --top 5 old.json new.json"],
    exit_codes: EXIT_BENCH,
    see_also: &["bench recurrence-fixtures"],
    ..COMMAND
};

const BENCH_INTERLACING: CommandSpec = CommandSpec {
    name: "interlacing",
    summary: "Time consecutive interlacing checks on a sequence",
    description: "Time the interlacing check of each consecutive pair of polynomials of \
a built-in sequence and print one tab-separated line per pair.",
    flags: &[
        option("sequence", "NAME", "Sequence name").default("eulerian"),
        option("max-index", "N", "Largest sequence index to generate")
            .default("20")
            .deprecated(&["max-n"]),
        option("repeat", "N", "Repeat each pair N times")
            .positive()
            .default("3"),
    ],
    examples: &["polytool bench interlacing --sequence eulerian --max-index 12 --repeat 5"],
    exit_codes: EXIT_BENCH,
    see_also: &["interlacing", "sequence"],
    ..COMMAND
};

const BENCH_REAL_ROOTEDNESS: CommandSpec = CommandSpec {
    name: "real-rootedness",
    aliases: &["real-rooted"],
    summary: "Verdict-checked timing suite on degree 20-80 families",
    description: "Run a timing suite over families of polynomials of degree 20-80. Each \
check has an exact expected verdict; any mismatch (or a verdict that differs from the \
baseline) is reported as a failure and exits with status 1.\n\n\
Check kinds: real_rooted, interlacing (strict, f << g), root_count (distinct real \
roots), hstar_identity (Ehrhart <-> h* conversion round trips).",
    output: BENCH_FORMATS,
    flags: &[
        switch("quick", "Small degrees (about 8-14); fast enough for CI"),
        option(
            "degrees",
            "D1,D2,...",
            "Degrees of the scaling families (each 4..=200)",
        )
        .default("20,40,60,80; quick: 8,14"),
        option("only", "TEXT", "Run only cases whose name contains TEXT"),
        option("repeat", "N", "Time each check N times")
            .positive()
            .default("1"),
        option(
            "baseline",
            "FILE",
            "Compare verdicts and timings with a saved JSON run",
        ),
        option(
            "max-slowdown",
            "X",
            "With --baseline, fail when a check is more than X times slower",
        )
        .real(),
        option(
            "jobs",
            "N",
            "Run N independent checks at a time (on N threads); results do not change",
        )
        .positive()
        .default("1"),
        switch(
            "concurrent-timing",
            "Allow --jobs above 1 (concurrent runs distort the timings)",
        ),
    ],
    details: "--max-slowdown applies to checks whose baseline median is at least 1 ms, \
and requires --baseline. The full default degree list takes a few minutes.\n\n\
--jobs N runs N independent checks at a time on N threads (it overrides POLYTOOL_THREADS and \
must agree with an explicit --threads); verdicts and their order are those of --jobs 1. \
Concurrent checks slow each other down, so --jobs above 1 needs --concurrent-timing. The JSON \
output (`polytool.bench.real-rootedness.v2`) records `jobs` and `threads`; a --baseline run with \
different values is refused.",
    examples: &[
        "polytool bench real-rootedness --quick",
        "polytool bench real-rootedness --quick --json > baseline.json",
        "polytool bench real-rootedness --quick --baseline baseline.json --max-slowdown 3",
    ],
    exit_codes: EXIT_BENCH,
    see_also: &["real-rooted", "bench interlacing"],
    ..COMMAND
};

const BENCH_KERNELS: CommandSpec = CommandSpec {
    name: "kernels",
    summary: "Micro-benchmarks of the exact arithmetic kernels",
    description: "Time the exact arithmetic kernels on deterministic seeded workloads over \
grids of degree, coefficient size and matrix size: polynomial multiplication and squaring, \
division and gcd over Q (including a large common factor), resultant, discriminant, \
distinct real-root counting, integer determinants, leading principal minors over Z[t] and \
rational kernels. Every case records a digest of its exact result so runs can be compared \
for correctness. `--emit-cases` writes the exact inputs as neutral JSON for external \
tools and `--check-results` compares externally computed results with polytool's.",
    output: BENCH_FORMATS,
    flags: &[
        switch(
            "quick",
            "Small grid; the whole run takes a few seconds in release",
        ),
        option("repeat", "N", "Time each case N times")
            .positive()
            .default("1"),
        option("only", "KERNEL,...", "Run only the named kernels"),
        option(
            "emit-cases",
            "DIR",
            "Write case inputs, polytool results and a manifest to DIR",
        ),
        option(
            "check-results",
            "DIR",
            "Compare `<id>.result.json` files in DIR with polytool's results",
        ),
        option(
            "jobs",
            "N",
            "Compute N cases at a time (on N threads); results and digests do not change",
        )
        .positive()
        .default("1"),
        switch(
            "concurrent-timing",
            "Allow --jobs above 1 in a timing run (concurrent cases distort the timings)",
        ),
    ],
    details: "Kernels: poly_mul, poly_square, poly_divrem_q, poly_gcd_q, resultant, \
discriminant, real_root_count, determinant, bareiss_determinant, leading_minors_poly, \
rational_kernel, integer_format, integer_parse (decimal, hex and byte codecs of exact \
integers). The JSON output (`polytool.bench.kernels.v1`) is not readable by \
`bench compare`. Use the same --quick/--only with --emit-cases and --check-results. \
--check-results exits with status 1 on any mismatch.

--jobs N computes N independent cases at a time on N threads (it overrides POLYTOOL_THREADS \
and must agree with an explicit --threads); the output order, results and digests are those of \
--jobs 1. Timings of concurrent cases are not comparable with sequential ones, so a timing run \
refuses --jobs above 1 unless --concurrent-timing is given; --emit-cases and --check-results \
accept --jobs freely. The JSON output records `jobs` and `threads`.",
    examples: &[
        "polytool bench kernels --quick",
        "polytool bench kernels --quick --check-results cases --jobs 8",
        "polytool bench kernels --only resultant,discriminant --repeat 5 --json",
        "polytool bench kernels --quick --emit-cases cases",
        "polytool bench kernels --quick --check-results cases",
    ],
    exit_codes: EXIT_BENCH,
    see_also: &["bench real-rootedness"],
    ..COMMAND
};

pub(crate) const BKW_SCOUT: CommandSpec = CommandSpec {
    name: "bkw-scout",
    group: GROUP,
    summary: "Scout BKW equal-modulus loci for a recurrence symbol",
    description: "Scout, numerically, the equal-modulus loci of the roots of a \
recurrence symbol on a grid of complex values of x. The result is floating-point \
evidence, not a proof; it comes with a Mathematica Reduce skeleton for exact follow-up.\n\n\
The symbol is given as z-coefficient polynomials in x in ascending z-degree, separated \
by semicolons. For example, F(x,z) = 1 - xz + z^2 is `1; -x; 1`. Without --symbol the \
symbol is read from standard input. All floating-point options must be finite; \
--min-imaginary-part must be nonnegative.",
    input: InputKind::Text,
    output: OutputKind::Formats {
        values: &["text", "json", "mathematica"],
        default: "text",
    },
    flags: &[
        option(
            "symbol",
            "TEXT",
            "Symbol coefficients, for example '1; -x; 1'",
        ),
        option("box", "R0 R1 I0 I1", "Complex x rectangle")
            .real()
            .values(4)
            .default("-3 3 -3 3"),
        option("grid", "N", "Use an N by N grid").default("61"),
        option("real-grid-points", "N", "Number of real-axis grid samples")
            .deprecated(&["grid-re"]),
        option(
            "imaginary-grid-points",
            "N",
            "Number of imaginary-axis grid samples",
        )
        .deprecated(&["grid-im"]),
        option("top", "N", "Number of candidates to print").default("20"),
        switch("include-real-axis", "Include samples with Im(x) = 0"),
        option(
            "min-imaginary-part",
            "EPS",
            "Minimum |Im(x)| unless the real axis is included",
        )
        .real()
        .deprecated(&["min-imag"]),
        option("refine-steps", "N", "Local coordinate-refinement steps").default("8"),
        switch("no-refine", "Disable local refinement"),
        option("tolerance", "EPS", "Positive Durand--Kerner root tolerance")
            .real()
            .deprecated(&["tol"]),
        option(
            "max-iterations",
            "N",
            "Positive Durand--Kerner iteration limit",
        )
        .positive()
        .deprecated(&["max-iter"]),
        switch(
            "mathematica",
            "Deprecated: also print the Mathematica skeleton (use --format mathematica)",
        )
        .hidden(),
    ],
    details: "--format mathematica prints only the exact Mathematica Reduce skeleton of the \
equal-modulus question. The hidden switch --mathematica (deprecated) adds the skeleton to \
the text output, or a `mathematica` string field to the JSON output.",
    examples: &[
        "polytool bkw-scout --symbol '1; -x; 1' --top 5",
        "echo '1; -x; 1' | polytool bkw-scout --box -2 2 -2 2 --grid 41 --json",
    ],
    exit_codes: EXIT_ANSWERED,
    see_also: &["recurrence theorems"],
    run: Some(crate::cmd_bkw_scout),
    ..COMMAND
};

pub(crate) const PF_PENCIL: CommandSpec = CommandSpec {
    name: "pf-pencil",
    aliases: &["pf-bidiagonal-pencil"],
    group: GROUP,
    summary: "Check built-in PF/Jensen endpoint pencils",
    usage: &[
        "pf-pencil --case <OEIS-ID> --degree <D> [OPTIONS]",
        "pf-pencil --case <OEIS-ID> --min-degree <A> --max-degree <B> [OPTIONS]",
        "pf-pencil --all-family-h --max-degree <B> [OPTIONS]",
    ],
    description: "Check built-in Family H PF-bidiagonal/Jensen endpoint pencils. Choose \
exactly one of --case and --all-family-h, and either --degree or --max-degree \
(optionally with --min-degree); --degree cannot be combined with the range options.",
    output: OutputKind::JsonSwitch,
    flags: &[
        option("case", "OEIS-ID", "Built-in case such as A036969"),
        option("degree", "D", "Check one old-row degree"),
        option("min-degree", "D", "First degree of a range").default("1"),
        option("max-degree", "D", "Last degree of a range"),
        switch("all-family-h", "Check all built-in Family H cases"),
        option(
            "lambdas",
            "LIST",
            "Comma-separated nonnegative integer lambdas",
        )
        .default("0,1,10,100"),
    ],
    details: "Supported cases:\n\n\
\x20\x20A036969 A071951 A080248 A156289 A160562 A269945\n\
\x20\x20A166960 A166961 A166962 A166972 A191935\n\
\x20\x20A371081 A371259 A390433 A198204",
    examples: &[
        "polytool pf-pencil --case A036969 --degree 4",
        "polytool pf-pencil --all-family-h --max-degree 6 --json",
    ],
    exit_codes: EXIT_ANSWERED,
    see_also: &["oeis"],
    run: Some(crate::cmd_pf_pencil),
    ..COMMAND
};
