//! Long `tool_help` pages: the request grammar of the tools whose description
//! in `tools/list` is capped at 600 bytes. `tool_help` returns the page below
//! when a tool has one, else the description.

/// The long help page of `tool`, when it has one.
pub(crate) fn page(tool: &str) -> Option<&'static str> {
    Some(match tool {
        "find_recurrence" => FIND_RECURRENCE,
        "find_recurrence_spaces" => FIND_RECURRENCE_SPACES,
        "transform_recurrence" => TRANSFORM_RECURRENCE,
        "exact_root_enclosures" => EXACT_ROOT_ENCLOSURES,
        "matrix_orbit" => MATRIX_ORBIT,
        "transform_recurrence_implicit" => TRANSFORM_RECURRENCE_IMPLICIT,
        "recurrence_theorems" => RECURRENCE_THEOREMS,
        "find_veronese_section_lifts" => FIND_VERONESE_SECTION_LIFTS,
        "certify_veronese_section_lift" => CERTIFY_VERONESE_SECTION_LIFT,
        "check_tnn_network" => CHECK_TNN_NETWORK,
        "recognize_brenti_strip_digraph" => RECOGNIZE_BRENTI_STRIP_DIGRAPH,
        "recognize_pf_network" => RECOGNIZE_PF_NETWORK,
        "check_left_production_matrix" => CHECK_LEFT_PRODUCTION_MATRIX,
        "search_recurrence_representations" => SEARCH_RECURRENCE_REPRESENTATIONS,
        "enumerate_real_rooted" => ENUMERATE_REAL_ROOTED,
        "search_implicit_relations" => SEARCH_IMPLICIT_RELATIONS,
        _ => return None,
    })
}

const FIND_RECURRENCE: &str = "\
Search adaptively for a polynomial recurrence. Provide exactly one of `polynomials`, \
`coefficients`, `expressions`, or `text`. Pass search controls such as \
`min_recurrence_length`, `max_recurrence_length`, degree bounds (`max_variable_degree`, \
`max_index_degree`, ...; the older abbreviated names such as `max_rec_len` are accepted \
as aliases), `try_denominator`, `fit_extra_rows`, `modular_prefilter`, and \
`max_candidates` as top-level arguments. `recurrence_json` is always returned; \
`include_code: true` adds Mathematica, Python and Sage code. When the found recurrence \
matches a supported interlacing theorem (weighted renewal, fixed-delay predecessor), the \
additive field theorem_matches lists conditional matches: exact hypotheses, conclusion, \
window and a finite boundary-row check. They are separate from the finite-fit evidence \
and never prove the recurrence for all n.\n\n`representations: true` finds several \
recurrence representations trading lag length against derivative order, with the same \
inputs and bounds, keeping one preferred exact fit per length/order bound pair. It \
returns polytool.recurrence-representations.v1: candidates with reusable recurrence_json \
objects, actual complexity, checked starting indices, finite-fit evidence, a \
nondominated frontier, and per-pair coverage. The candidate budget is global; incomplete \
coverage is explicit. No automatic denominator escalation. These are finite-data \
candidates, not all-rank certificates, a complete annihilator basis, or nonexistence \
proofs. recurrence_json is always included with exact seed/singularity metadata; \
include_code has no effect there. Supplying lean_name requests checked Lean output or a \
refusal reason; without it neither Lean field is present. lean_theorems adds splits and \
applicable nonzero theorem stubs and real_rooted_from_index to the record.";

const FIND_RECURRENCE_SPACES: &str = "\
Compute complete bounded recurrence spaces with exact kernel/rank certificates. request \
is a JSON object with shapes (kind: box with length, derivative_order, index_degree, \
variable_degree, leading_index_degree; or kind: explicit with target_lag and monomials), \
domain_start (original zero-based index by default), and source {coefficients: ascending \
rational-string polynomial rows, seeds: exactly k rows, origin}, source_recurrence \
(existing recurrence.v1), or rows plus row_origin. Alternatively indexed_source uses \
coefficients[i][n_power][X_power] for monic pure-lag sources polynomial in n, with a \
replayable jet-state propagator. Shape kind automatic_variable_degree removes the RHS \
X-degree cap while retaining index/leader bounds. include_leader_coverage returns a \
sum-of-squares leader combination. Optional coefficient_rescaling {kind: \
factorial_power, power: m >= 1} (constant-index source only, no automatic shapes) \
searches Q[n] = T(P[n]) with T(X^k) = X^k/(k!)^m; each result then carries \
rescaling_bound, certifying the complete space from r(U+m(A+J)+1) residuals. Positive \
identities are conditional_on_source; rows-only positives are exact_fit. Dual negatives \
prove absent_in_shape from rows alone. Returns polytool.recurrence-spaces.v1, including \
full kernels, successors, bounded frontier, singular-rank diagnostics and explicit \
incomplete results. No spectral or unrestricted-order claim.";

const TRANSFORM_RECURRENCE: &str = "\
Apply an exact change of polynomial coordinates and transport a defining recurrence. \
request: {transformation: {kind: multiply_power {power} | divide_power {power} (needs \
x^r | P_n) | reversal {schedule} (x^(d_n) P_n(1/x)) | affine {a, b} (P_n(a x + b)) | \
mobius {a, b, c, e, schedule} ((c x + e)^(d_n) P_n((a x + b)/(c x + e)), ae - bc != 0) | \
f_polynomial {schedule} | gamma {schedule} (symmetry index d_n) | \
symmetric_decomposition {schedule} (P_n = a_n + x b_n)}, rationals as strings; schedule \
{first_index, first_degree, step, last_index?} gives d_n = first_degree + step*(n - \
first_index) on an explicit index domain. Source: source_recurrence \
(polytool.recurrence.v1 with seeds), oeis_id (bundled family) or rows with row_origin; \
row_count rows are generated from a source. Optional search ({} for defaults) fits \
independently in the new coordinates. Returns polytool.recurrence-transform.v1: exact \
row map, inverse and image conditions, transformed states, exact reconstruction, \
condition statuses (certified_all_indices from the source rule, or \
checked_supplied_rows), the transported rule (evidence transported_identity, with \
transformed seeds) and the independent fit (evidence finite_fit), kept separately. Gamma \
coordinates P_n = (1+x)^(d_n) G_n(x/(1+x)^2) transport a rule when the symmetric (even) \
and antisymmetric (odd) parts of the cleared identity are proportional, otherwise the \
transport error names both parts. When the independent (rank-two) parts can be stated \
exactly (homogeneous rule without (-1)^n factors), transported.system holds the \
two-relation system instead: the even part and its odd companion as implicit relations \
of the gamma rows (evidence transported_identity, conditional on the symmetry \
condition). Optional root_domain ({} for defaults, or {candidate_intervals, assumptions, \
default_window, max_candidate_intervals, max_observed_rows, max_observed_degree}; \
interval {lower?, upper?} with endpoints {value, per_index?, closed?}, an omitted end is \
infinite; assumption {subject: source|transformed, component?, property: \
real_rooted|real_rooted_in|real_roots_in, interval?, first_index?, last_index?, note?}) \
attaches root implications (direction, hypotheses with status, converse), claims \
labelled finite_exact_observation, supplied_assumption, proposed_interval, \
completed_recurrence_induction or certified_family_invariant, the Rolle recurrence match \
Q_m = s(m) D^j(g Q_(m-1)) (also g(x)(c(m) + l(m) x) and index-dependent intervals, \
checked symbolically; gamma transfers only inside (-inf, 1/4]) with its interval \
attempts, and exact root enclosures; the algebraic results never depend on it.";

const EXACT_ROOT_ENCLOSURES: &str = "\
Exact real-root enclosures with multiplicities. request: {polynomials: [[ascending \
rational strings]], max_width?: rational (default refinement width 1/1024), interval?: \
{lower?, upper?} with endpoints {value, per_index?, closed?} (omitted end infinite; \
value + per_index * n with n = first_index + position), first_index?}. Returns \
polytool.root-enclosures.v1 items with degree, valuation, real_rooted, real_root_count \
(with multiplicity), enclosures {lower, upper, multiplicity} (lower == upper is an exact \
rational root; otherwise exactly one root lies strictly inside and neither endpoint is a \
root) and exact interval verdicts real_roots_in_interval and real_rooted_in_interval. \
Each verdict is exact for the given polynomial only.";

const MATRIX_ORBIT: &str = "\
Certify stationary affine interlacing-matrix orbits, or replay a saved certificate. \
request: {recurrence: recurrence.v1 with seeds, state_system?: {matrix: square ascending \
rational-string polynomials, start_vector: ascending rational-string polynomials, \
projection: constant rational strings}}. Automatic recognition searches companion forms \
of orders 1..4 and threshold/separated-characteristic shapes of orders 1..3. Supplied \
dimensions 1..5; <=4096 ordering/positive triangular basis candidates. Checks a matrix \
annihilating identity, every scalar seed, nonnegative transformed seed and projection, \
ordered seed interlacing, every quantified Branden Theorem 8.5 pencil by exact affine \
copositivity, and all-index nonvanishing by finite support cycles. Returns \
polytool.matrix-orbit.v1 with proved or not_proved; only nonzero real-rootedness of \
projected rows is concluded, without consecutive interlacing. verify=true takes a saved \
report in request; Rust replay is not Lean replay.";

const TRANSFORM_RECURRENCE_IMPLICIT: &str = "\
Map a sequence with a defining rule by a diagonal coefficient map or a derivative \
antecedent and transport the rule into an implicit differential relation (derivatives on \
any row). request: {transformation: {kind: diagonal, weight: {kind: factorial_power \
{power} (lambda = 1/(k!)^m) | binomial {m} (lambda = binom(k+m,m), Q = W_m P) | \
inverse_binomial {m} (P = W_m Q) | product {scale, factorial_exponent, factors: \
[{coeffs: {coeffs}, exponent}]}} | {kind: derivative_antecedent, g: [..]} (P_n = D^m(g \
Q_n)/m!, m = deg g)}, source_recurrence (polytool.recurrence.v1 with seeds) or oeis_id, \
row_count, optional source_relations / target_relations [{relation: {terms: [{shift, \
deriv_order, coeff: {coeffs}}]}, first_base}], boundary_conditions [{condition: {terms: \
[{shift, coefficient_index, coeff}]}, first_base}], search ({} fits a successor rule and \
tries a reconstruction certificate). Returns polytool.recurrence-implicit.v1: map \
conditions (certified_all_indices or checked_supplied_rows), transported relations with \
clearing certificates (one common multiplier H, certified exceptional indices and their \
coefficient conditions; uncertified sets stay visible), reconstruction certificates L o \
T = sum H_nu S^nu M, a generating description with an assessment \
(equivalent_description, certified_consequence, finite_evidence, inconsistent_seeds) \
whose uniqueness argument is separate from annihilation, additional row relations, and \
the search (finite_fit or certified_by_reconstruction). Optional root_domain (as in \
transform_recurrence) adds root_domain: multiplier-sequence (diagonal; Laguerre f(k) \
with real roots <= 0, 1/k!, products) or Rolle (derivative antecedent, Q => P only) \
adapters with direction and exact hypotheses, Rolle inductions on the defining rule and \
on a certified fit, transfers only in the certified direction, assumptions, a \
jensen_fixed_cap test (fixed_cap evidence only) and exact root enclosures.";

const RECURRENCE_THEOREMS: &str = "\
Check a supplied recurrence JSON record (polytool.recurrence.v1, e.g. recurrence_json \
from find_recurrence) against the supported interlacing theorems: \
weighted_renewal_window (P_n = sum_j r_j t^j P_(n-1-ell*j), real-rooted nonnegative \
seed, window d*s <= d*ell+1) and fixed_delay_predecessor_window (P_n = P_(n-1) + w(n) t \
P_(n-L), polynomial weight certified nonnegative on all integers n >= 1, window B - A <= \
L). Returns polytool.recurrence-theorems.v1 with finite_evidence, theorem_matches (exact \
hypotheses, conclusion, window, boundary check of the record's initial rows, remaining \
obligations, proof_status paper_proof_not_lean_checked) and rejected_theorems with \
reasons. Matches are conditional: the caller must still establish the recurrence for the \
intended sequence for all n.";

const FIND_VERONESE_SECTION_LIFTS: &str = "\
Search for Veronese-section lifts of a sequence Q_n(y) given as a polytool.recurrence.v1 \
record: parents P_n(x) with a constant-coefficient recurrence and polynomial seeds such \
that Q_n = V_(r,j)(P_n) for all n >= n0, where V_(r,j)(P)(y) = sum_k [x^(r k + j)] P(x) \
y^k. A real-rooted parent with coefficients of one sign has zero or real-rooted sections \
(Polya frequency sequences), so a lift transfers real-rootedness. Supported input: \
derivative-free terms with coefficients independent of n, no (-1)^n factors, a constant \
or no denominator, no inhomogeneous term, order at most 12. For each modulus r = \
2..max_modulus, chi(L, x^r) is factored over Q and each monic divisor G with r deg_L G \
<= d is kept when its norm prod_(w^r=1) G(L, w x) divides chi; seeds are solved exactly \
and the first d rows compared, which proves the identity for all n. Returns \
polytool.recurrence-veronese-lifts.v1: input_characteristic_polynomial ([i][j] = \
coefficient of L^i y^j, exact strings, with _text), lifts (modulus, residue, status \
proved_product_parent | proved_parent_route | parent_real_rootedness_open | \
parent_row_zero | parent_row_mixed_signs | parent_row_not_real_rooted, \
failing_row_index, statement, parent/section characteristic polynomials and cofactor \
with _text forms, parent_recurrence as a polytool.recurrence.v1 record with seeds for \
generate_recurrence_rows, parent_row_check), rejected_candidates (reason \
norm_does_not_divide | seeds_not_determined | seeds_not_polynomial | row_mismatch), \
skipped_moduli, exhausted_budget and tail_first_index (present when supplied rows before \
that index do not follow the recurrence and were dropped). proved_product_parent and \
proved_parent_route (an open parent proved by the shared parent provers) are proofs; the \
search is bounded and finding nothing proves nothing.";

const CERTIFY_VERONESE_SECTION_LIFT: &str = "\
Certify one candidate Veronese-section lift Q_n = lambda(n) V_(r,j)(P_(n+s)) of a \
sequence Q_n(y) given as a polytool.recurrence.v1 record (index-dependent coefficients, \
derivatives on earlier rows and a denominator f(n,y) allowed; order at most 12), where \
V_(r,j)(P)(y) = sum_k [x^(r k + j)] P(x) y^k. The candidate gives modulus r (2..4), \
residue j, the parent P as a polytool.recurrence.v1 record whose denominator is free of \
x, an index shift s (|s| <= 4) and a gauge lambda (none, ratio lambda(n)/lambda(n-1) = \
a(n)/b(n) with lambda(n0), or closed a(n)/b(n)). Rows are compared exactly (a difference \
refutes the candidate); then e_j^T M (M the input rule) is pseudo-divided by the \
transported parent system phi(L~) (x -> X, D -> section derivative matrix): remainder \
zero gives a forward certificate w(n) e_j^T M = sum H_nu S^nu phi(L~), which with the \
exceptional bases (roots of w) and the identifying rows checked exactly proves the \
identity for all n >= n0; a nonzero remainder leaves supported_by_rows (evidence only). \
The parent is then proved by a periodic product P_(n+k) = c(x) P_n, a paper theorem \
(match_recurrence_theorems, canonical boundary), or a root-domain claim of \
transform_recurrence (identity, f_polynomial, reversal, inverse f-map; source \
real-rooted in (-inf, 0], unconditional, all indices), or matched to a caller \
attestation (conditional verdict). Returns polytool.recurrence-veronese-certificate.v1: \
candidate, identity (status certified with the replayable forward_division certificate | \
supported_by_rows | refuted with index), parent_proof (status proved | \
conditional_on_attestation | not_proved | refuted, route, attempts), verdict (proved | \
conditional_on_attestation | identity_certified_parent_open | \
identity_certified_parent_refuted | identity_supported_by_rows | identity_refuted), \
statement, lean_replay not_attempted, notes. Only verdict proved is a proof that every \
Q_n is zero or real-rooted with nonpositive roots.";

const CHECK_TNN_NETWORK: &str = "\
Decide exactly whether the coefficient triangle r_{n,k} = [t^k] P_n of monic rows P_0 \
(or P_1), P_1, ... with deg P_n = n (or given `matrix` rows, square lower-triangular or \
triangular) is lower-unitriangular and totally nonnegative (TNN). On success returns the \
canonical planar network weights lambda[n][k] (vertical edge (n+1,k) -> (n,k)) and \
whether the network's path matrix re-evaluates to the input; on failure the reason \
(shape, negative entry, or an explicit negative minor with zero-based rows/cols and \
exact value). With chain=true also returns the chain polynomials p_0 = 1, p_n = t \
sum_{k<n} r_{n,k} p_k with checks of real-rootedness in [-1,0] and consecutive \
interlacing (Branden--Saud Maia Leite, arXiv:2412.06595, Thm 3.7: these hold when the \
matrix is TNN). Guardrail: TNN of the matrix does NOT make the row polynomials \
real-rooted ([[1,0,0],[1,1,0],[1,1,1]] is TNN with row 1+t+t^2).";

const RECOGNIZE_BRENTI_STRIP_DIGRAPH: &str = "\
Search exactly for a planar strip digraph (edges from column x to x+1 depending only on \
the height, monotone targets) whose path counts from (0,0) to (n,k) are the coefficients \
[t^k] P_n of the input rows (P_1, P_2, ... with P_0 = 1 implicit, or first_index=0; the \
old name first_row_index is accepted). Bounds: max_target_span, weights \
(rational|integer), max_search_nodes, max_integer_search_nodes. Verdict: certified \
(digraph re-verified against every row), impossible_within_bounds (exact), or \
inconclusive (budget exhausted). Guardrail: a certificate proves that the coefficient \
matrix of P_0..P_N is TNN (Lindstrom--Gessel--Viennot), NOT that the rows are \
real-rooted or PF ([1+t, 1+t+t^2] is certified); it covers only the supplied prefix.";

const RECOGNIZE_PF_NETWORK: &str = "\
Search exactly for a planar network on {0..N} x Z that is invariant under height shifts \
(steps (length, rise, weight) into each column n stand for the edges (n-length, y) -> \
(n, y+rise) at every height y, so P_n = sum weight * t^rise * P_(n-length), P_0 = 1) \
whose rows are the input polynomials (P_1, P_2, ... or first_index=0; the old name \
first_row_index is accepted). Valid networks have primitive steps and no crossing edges; \
then the Toeplitz matrix of every row is a path matrix of fully compatible sources and \
sinks, hence TNN (Lindstrom--Gessel--Viennot, Brenti 1995), so every supplied row is a \
Polya frequency sequence: real-rooted with nonpositive zeros. Bounds: max_step_length, \
max_rise, weights (rational|integer), max_search_nodes, max_integer_search_nodes. \
Verdict: certified (re-verified: planarity, rows, rebuilt Toeplitz windows), \
impossible_within_bounds (exact; a non-real-rooted row rules out every network), or \
inconclusive. Guardrail: certifies PF rows, NOT TNN of the coefficient matrix (that is \
check_tnn_network / recognize_brenti_strip_digraph); covers only the supplied rows.";

const CHECK_LEFT_PRODUCTION_MATRIX: &str = "\
Chen--Fu--Ruan (arXiv:2512.08369) certificate for a triangle: rows P_0 (or P_1), P_1, \
... with deg P_n = n form a lower-triangular A with nonzero diagonal; compute exactly \
the leading block Q_N of its left production matrix Q = A (1 + A^{-1}) (a_{n,0} = \
q_{n,0}, a_{n,k} = sum_{i=k..n} q_{n,i} a_{i-1,k-1}) and decide whether Q_N is TNN. If \
so (certificate re-verified: regeneration, TNN, unified-network Toeplitz windows), rows \
P_0..P_N are Polya frequency sequences (real-rooted, nonpositive zeros) and A_N and its \
reversal are TNN; an explicit planar network Q_N = L D is returned. Otherwise returns \
the failure and a negative minor when found. Guardrail: sufficient, not necessary \
(Eulerian rows are real-rooted, yet q_{4,2} = -5); covers only the supplied rows.";

const SEARCH_RECURRENCE_REPRESENTATIONS: &str = "\
Bounded queue search over equivalent representations of one polynomial sequence. \
request: {source_recurrence (polytool.recurrence.v1 with seeds and first_index) | \
oeis_id | rows (exploratory fits only), row_origin, row_count (default 12), \
transformations: [registry maps as in transform_recurrence / \
transform_recurrence_implicit: multiply_power, divide_power, reversal, affine, mobius, \
f_polynomial, gamma, symmetric_decomposition, diagonal, derivative_antecedent, and the \
lossy derivative {order} whose lost coefficients are recorded as lost_data], search (fit \
bounds, default max_rec_len 2, max_var_deg 2, max_idx_deg 1, max_diff_deg 1, \
try_denominator true, max_candidates 2000), fits (default true), certified_spaces \
(default true: complete spaces after factorial diagonal maps), space_shapes, root_domain \
(optional, attached to coordinate-change steps), limits {max_depth 2, \
max_representations 16, max_steps 160, max_sources_per_edge 2, max_space_shapes 16, \
...}}. Each representation applies every allowed map, deduplicates maps by certified \
equality of normal forms (never by matching rows), reconstructs the source exactly, \
transports its certified relations (replayable polytool.recurrence-transform.v1 / \
polytool.recurrence-implicit.v1 steps), certifies complete spaces, fits the new \
coordinates, and feeds certified relations to later steps (implicit-only relations \
through diagonal, derivative_antecedent and derivative maps as implicit_relation steps; \
for the lossy map the parent's description is assessed with and without the lost data). \
Returns polytool.recurrence-representation-search.v1: representations with ranked \
descriptions labelled finite_fit, certified_annihilating_relation or \
equivalent_generating_description (with seeds, conditions and a uniqueness assessment), \
edges (new_representation, duplicate_map, rejected, skipped_budget), a global ranking \
(shift length, derivative order, coefficient degree, index degree, components, \
reconstruction cost), budget events and status complete | budget_exhausted. Vector \
representations (after symmetric_decomposition) are expanded as well: scalar bijective \
maps act componentwise (a degree schedule acts on b at d_n - 1), certified vector \
systems are transported exactly through Möbius-class maps (steps[k].vector_transport), \
states are fitted by first-order vector systems (kind vector_fit), and vector \
descriptions carry vector_assessment (uniqueness). certified_spaces also covers \
Möbius-class maps, polynomial diagonal weights and derivative maps (implicit_spaces, \
polytool.recurrence-implicit-search.v1). A rank-two gamma transport is a \
transported_gamma_system description (even part and odd companion), certified only where \
the symmetry of the rows is certified.";

const ENUMERATE_REAL_ROOTED: &str = "\
List EVERY real-rooted integer polynomial p(x) = a_0 x^n + a_1 x^(n-1) + ... + a_n of \
degree n whose first t leading coefficients are prescribed (3 <= t <= n + 1, a_0 != 0 of \
either sign); reducible polynomials and repeated roots are included. Exact \
Greaves--Syatriadi derivative-tower search (arXiv:2504.09241) with certified endpoints; \
no floating point. Arguments: degree (2..=32), leading_coefficients_descending (a_0, \
a_1, ..., a_(t-1) in DESCENDING order; integers or exact decimal strings of at most 256 \
bits; alias leading_desc), and optional budgets max_results (default 500, maximum 2000), \
max_search_nodes (default 5000, maximum 25000), max_coefficient_bits (default 1024, \
maximum 2048); a larger value is rejected. Returns the fields of `polytool \
enumerate-real-rooted --json`: polynomials as ASCENDING exact integer strings c_0..c_n \
(c_k = a_(n-k)) sorted lexicographically by (a_t, ..., a_n), count, status complete (the \
full set, possibly empty) or resource_limit (an initial segment of the full sorted set; \
limit_reached names max_nodes, max_results or max_coefficient_bits), the applied limits, \
and deterministic search stats. A complete enumeration is a certified finite computation \
for that one prefix, not a statement about a family; with only two prescribed \
coefficients the set can be infinite, which is why t >= 3 is required.";

const SEARCH_IMPLICIT_RELATIONS: &str = "\
Search implicit differential relations sum c(n,x) D^j Q[n+i] = 0 (derivatives on any \
row, the newest included) directly from exact rows. request: {source_recurrence \
(polytool.recurrence.v1 with seeds) | oeis_id | rows + row_origin (finite fits only), \
row_count (default 12), transformation (optional scalar registry map Q = T(P), e.g. \
diagonal factorial_power, derivative_antecedent, or the lossy {kind: derivative, order: \
m}), domain_start, supports: [{role: successor | implicit_successor | row_equation, \
max_shift, derivative_order, index_degree, variable_degree}] (default implicit_successor \
(1,1,1,1) and row_equation (0,2,1,1)), conditions (default true), condition_index_degree \
(default 1), limits (complete-space limits)}. Each support is one exact kernel with a \
rank certificate. With a constant-index monic pure-lag source and the identity, \
factorial_power or derivative map a finite theorem makes the kernel the complete space \
of all-index relations (certified_complete_space); otherwise representatives are \
finite_fit, or certified_by_division when M o T = sum H_nu S^nu L for the defining rule \
L. Empty leader projections are absent_in_support (rows_only_obstruction). Exceptional \
indices of a leader trigger a coefficient-condition search (complete under the same \
source by a truncation theorem). Returns polytool.recurrence-implicit-search.v1 with \
representatives (role, evidence, generating description and assessment: \
equivalent_description, certified_consequence, finite_evidence). Further finite \
theorems: Möbius-class maps (multiply_power, divide_power, affine; reversal, mobius, \
f_polynomial with an unbounded schedule) need k(max(u+s)+1) residuals (the transported \
source is monic and index free over Q(x)); diagonal weights c (k!)^(-m) prod \
f_j(n,k)^(e_j) with all e_j > 0 (binomial, product) need k(max(u+s)+w+1) for m = 0 or \
k(U+m(A+J)+w+1), w the total (n,k) degree; source.completeness_basis names the theorem.";
/// The `verify_report` page, generated from the replay registry
/// (`polytool_json::replay::REPORT_SCHEMAS`).
pub(crate) fn verify_report_page() -> String {
    let mut page = String::from(
        "Replay a report exactly, dispatching on its `schema` key. Give exactly one of \
`report` (the JSON object or its JSON text) or `report_id` (a stored report). \
`expected_request` applies only to polytool.recurrence-spaces.v1 reports: the report must \
answer that independently supplied request. A replay recomputes the report's claims and \
returns {schema, verified: true, ...summary fields}; an altered report, a malformed one, \
limits above the service ceilings or a schema without a service replay are errors. Rust \
replay is not Lean replay.\n\nReplayable here (schema: producing tool):\n",
    );
    let mut command_line_only = Vec::new();
    for entry in polytool_json::replay::REPORT_SCHEMAS {
        match entry.replay {
            Some(replay) if replay.service => page.push_str(&format!(
                "  {}: {}\n",
                entry.schema,
                entry.tool.unwrap_or("-")
            )),
            Some(_) => command_line_only.push(entry.schema),
            None => {}
        }
    }
    page.push_str(&format!(
        "\nReplayed only by the command line (`polytool verify`): {}.",
        command_line_only.join(", ")
    ));
    page
}
