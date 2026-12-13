// Exact affine-normalized check of the N=12 boundary inverse question over F_5^2.
// A sequence has point multiplicity at most two and line mass at most six.
// Run with node and k = 5 or 6. For k = 5 all failures must be on two
// parallel lines. For k = 6 there must be no failures.
const K = Number(process.argv[2] ?? '5');
if (K !== 5 && K !== 6) throw Error('Expected selection count 5 or 6');

const p = 5;
const full = (1 << 25) - 1;
const columns = new Int32Array(5);
const lines = new Int32Array(30);
const sums = new Int32Array(K + 1);
let normalized = 0;
let admissible = 0;
let failures = 0;
let twoRowFailures = 0;
const failuresByDoubles = new BigUint64Array(7);
const missingCountHistogram = new Map();

function population(n) {
    n -= (n >>> 1) & 0x55555555;
    n = (n & 0x33333333) + ((n >>> 2) & 0x33333333);
    return (((n + (n >>> 4)) & 0x0f0f0f0f) * 0x01010101) >>> 24;
}

for (let i = 0; i < 25; i++) {
    const x = Math.floor(i / 5);
    const y = i % 5;
    for (let d = 0; d < 5; d++) {
        if (y + d < 5) columns[d] |= 1 << i;
        lines[5*d + (x + d*y) % 5] |= 1 << i;
    }
    lines[25 + y] |= 1 << i;
}

function translate(bits, idx) {
    const row = 5*Math.floor(idx / 5);
    const y = idx % 5;
    const rotated = ((bits << row) | (bits >>> (25 - row))) & full;
    return ((rotated & columns[y]) << y) | ((rotated & ~columns[y]) >>> (5 - y));
}

function onTwoParallelLines(support) {
    for (let direction = 0; direction < 6; direction++) {
        for (let a = 0; a < 5; a++) {
            for (let b = a + 1; b < 5; b++) {
                const cover = lines[5*direction+a] | lines[5*direction+b];
                if ((support & ~cover) === 0) return true;
            }
        }
    }
    return false;
}

function check(doubled, single) {
    normalized++;
    for (const line of lines) {
        if (2*population(line & doubled) + population(line & single) > 6) return;
    }
    admissible++;
    sums.fill(0);
    sums[0] = 1;
    for (let points of [doubled, doubled, single]) {
        while (points) {
            const point = 31 - Math.clz32(points & -points);
            points &= points-1;
            for (let k = K; k >= 1; k--) sums[k] |= translate(sums[k-1], point);
        }
    }
    if (sums[K] !== full) {
        failures++;
        const d = population(doubled);
        failuresByDoubles[d]++;
        const missing = 25-population(sums[K]);
        missingCountHistogram.set(missing, 1+(missingCountHistogram.get(missing)||0));
        if (K === 6 || !onTwoParallelLines(doubled | single)) {
            throw Error(JSON.stringify({kind:'unexpected missing sum', K, doubled, single,
                                        sumset:sums[K], missing}));
        }
        twoRowFailures++;
    }
}

function chooseSingles(doubled, single, available, left) {
    if (!left) return check(doubled, single);
    while (population(available) >= left) {
        const bit = available & -available;
        available -= bit;
        chooseSingles(doubled, single | bit, available, left-1);
    }
}

function chooseDoubles(doubled, available, left, ones) {
    if (!left) return chooseSingles(doubled, 0, full ^ doubled, ones);
    while (population(available) >= left) {
        const bit = available & -available;
        available -= bit;
        chooseDoubles(doubled | bit, available, left-1, ones);
    }
}

// Every admissible support spans. Normalize a noncollinear frame, using as
// many doubled sites as possible. If three doubled sites are collinear, their
// mass already saturates a line, so this exceptional normalization occurs
// only when there are exactly three doubled sites.
const origin = 1;
const horizontal = 1 << 5;
const vertical = 2;
const frame = origin | horizontal | vertical;
chooseSingles(0, frame, full ^ frame, 9);
chooseSingles(origin, horizontal | vertical, full ^ frame, 8);
chooseSingles(origin | horizontal, vertical, full ^ frame, 7);
for (let x = 2; x < 5; x++) {
    const triple = origin | horizontal | (1 << (5*x));
    chooseSingles(triple, vertical, full ^ (triple | vertical), 5);
}
for (let d = 3; d <= 6; d++) chooseDoubles(frame, full ^ frame, d-3, 12-2*d);

console.log({normalized, admissible, failures, twoRowFailures,
    failuresByDoubles:Array.from(failuresByDoubles, x=>x.toString()),
    missingCountHistogram:Object.fromEntries([...missingCountHistogram.entries()].sort((a,b)=>a[0]-b[0]))});
