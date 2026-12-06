// The picker uses selected windows of the bundled OEIS coefficient rows.
const SEQUENCE_CATALOG = {
  A171608: {
    title: 'compare length 3/order 0, length 2/order 1, length 1/order 2',
    count: 40,
    trimPadding: true,
    comments: ['# Choose Compare representations with depth 3, t-degree 3, n-degree 1, D-order 2.'],
  },
  A001263: {
    title: 'Narayana numbers — peaks on Dyck paths and parking-function refinements',
    count: 14,
    comments: EXAMPLES.narayana.lines.filter(line => line.startsWith('#')),
    multiplyByVariable: true,
  },
  A033282: {
    title: 'Polygon dissections and two-pattern-avoiding parking-function ascents',
    count: 10,
  },
  A126216: {
    title: 'Schröder paths and reciprocal two-pattern-avoiding parking-function descents',
    count: 10,
  },
  A390883: {
    title: 'Toric g-vectors of associahedra and weak parking-function ascents',
    count: 12,
  },
  A120987: {
    title: 'Ternary words by number of strictly increasing runs',
    count: 11,
  },
  A134434: {
    title: 'Permutations by descents whose top entry is even',
    count: 12,
  },
  A008288: {
    title: 'Delannoy numbers read by antidiagonals',
    count: 12,
  },
  A219836: {
    title: 'Derangements by number of descents',
    count: 12,
  },
  A008292: {
    title: 'Eulerian numbers — permutations by number of descents',
    count: 14,
    comments: EXAMPLES.eulerian.lines.filter(line => line.startsWith('#')),
  },
  A008517: {
    title: 'Second-order Eulerian numbers — Stirling-permutation descents',
    count: 14,
    comments: EXAMPLES.stirling_permutations.lines.filter(line => line.startsWith('#')),
    multiplyByVariable: true,
    initialRows: ['1'],
  },
  A008303: {
    title: 'Permutations by number of peaks',
    count: 12,
  },
  A019538: {
    title: 'Ordered set partitions by number of blocks',
    count: 12,
  },
  A035607: {
    title: 'Cubic-lattice points by L1 norm',
    count: 12,
  },
  A039755: {
    title: 'Type-B Stirling numbers of the second kind',
    count: 10,
  },
  A046739: {
    title: 'Permutations with no successions, by number of rises',
    count: 12,
    skip: 3,
  },
  A055151: {
    title: 'Motzkin polynomials — noncrossing matchings by number of edges',
    count: 15,
    skip: 1,
    comments: EXAMPLES.motzkin.lines.filter(line => line.startsWith('#')),
  },
  A059427: {
    title: 'Permutations by number of alternating runs',
    count: 9,
  },
  A060187: {
    title: 'Type-B Eulerian numbers — signed permutations by descents',
    count: 10,
  },
  A065826: {
    title: 'Eulerian numbers weighted by the number of rises',
    count: 12,
    skip: 2,
  },
  A089627: {
    title: 'The binomial-product triangle C(n,2k)C(2k,k)',
    count: 12,
  },
  A091044: {
    title: 'Odd entries in even rows of Pascal’s triangle',
    count: 10,
  },
  A099759: {
    title: 'A doubled Eulerian recurrence',
    count: 12,
    skip: 2,
  },
  A104684: {
    title: 'Bilateral Schröder paths by number of diagonal steps',
    count: 12,
  },
  A108558: {
    title: 'Type-D lattice crystal-ball differences',
    count: 12,
  },
  A110319: {
    title: 'RNA secondary structures by number of blocks',
    count: 12,
  },
  A141689: {
    title: 'The average of the Eulerian and Pascal triangles',
    count: 12,
    skip: 2,
  },
  A155495: {
    title: 'The binomial-product triangle C(2n,2k)C(n,k)',
    count: 12,
    skip: 2,
  },
  A156289: {
    title: 'Even-line rhyme patterns by number of rhymed sounds',
    count: 12,
  },
  A321331: {
    title: 'Stirling set partitions with a distinguished block',
    count: 12,
  },
  A348576: {
    title: 'Ordered set partitions whose first block has size at least two',
    count: 12,
    skip: 2,
  },
};

function catalogExampleLines(id, example) {
  const skip = example.skip || 0;
  const rows = JSON.parse(wasm_bindgen.oeis_rows(id, skip + example.count));
  if (rows.error) throw new Error(rows.error);
  const lines = rows.slice(skip).map(row => {
    if (example.trimPadding) {
      while (row.length > 1 && row[row.length - 1] === '0') row.pop();
    }
    if (example.multiplyByVariable) row.unshift('0');
    return row.join(', ');
  });
  const comments = example.comments || [`# ${id}: ${example.title}.`, `# OEIS: https://oeis.org/${id}.`];
  return [...comments, ...(example.initialRows || []), ...lines];
}
