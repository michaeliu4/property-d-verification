// Exact check of N=13, p=5 in the shorter sequence question. Run with Node.
// Each point (x,y) is bit 5x+y. A repeated normalized input is harmless.
// The affine group preserves full coverage at each fixed cardinality.
const full = (1 << 25) - 1;
const columns = new Int32Array(5);
const lines = new Int32Array(30);
const sums = new Int32Array(7);
let count = 0;
let valid = 0;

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

for (let i = 0; i < 25; i++) {
    for (let j = 0; j < 25; j++) {
        const x = (Math.floor(i/5) + Math.floor(j/5)) % 5;
        const y = (i + j) % 5;
        if (translate(1 << i, j) !== (1 << (5*x + y))) throw Error('Translation error');
    }
}

function check(doubled, single) {
    count++;
    for (const line of lines) {
        if (2*population(line & doubled) + population(line & single) > 7) return;
    }
    valid++;
    sums.fill(0);
    sums[0] = 1;
    for (let points of [doubled, doubled, single]) {
        while (points) {
            const point = 31 - Math.clz32(points & -points);
            points &= points-1;
            for (let k = 6; k >= 1; k--) sums[k] |= translate(sums[k-1], point);
        }
    }
    // The complement map covers lengths 7, 8, 9 from lengths 6, 5, 4.
    if ((sums[4] & sums[5] & sums[6]) !== full) {
        throw Error(JSON.stringify({doubled, single, sums: Array.from(sums)}));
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

// Normalize a noncollinear triple to the origin and the two unit vectors.
// The support spans since it has at least seven elements. Use as many
// doubled points in the frame as possible. Four doubled points on a line
// would violate the line bound, leaving just one collinear exception.
const origin = 1;
const horizontal = 1 << 5;
const vertical = 2;
const frame = origin | horizontal | vertical;
chooseSingles(0, frame, full ^ frame, 10);
chooseSingles(origin, horizontal | vertical, full ^ frame, 9);
chooseSingles(origin | horizontal, vertical, full ^ frame, 8);
for (let x = 2; x < 5; x++) {
    const triple = origin | horizontal | (1 << (5*x));
    chooseSingles(triple, vertical, full ^ (triple | vertical), 6);
}
for (let m = 3; m <= 6; m++) chooseDoubles(frame, full ^ frame, m-3, 13-2*m);
console.log({normalized:count, admissible:valid, failures:0});
