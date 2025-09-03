import { readFileSync } from 'fs';

// ---- Config ----
// File with your JSON (paste your object into this file)
const FILE = 'data2.json';

// Optional: set a prime modulus p for proper Shamir reconstruction.
// Leave as null to run in exact rational mode (no modulus).
const PRIME = null; // e.g., BigInt('170141183460469231731687303715884105727') // (example prime)

// ---- Helpers ----
function parseInBase(str, base) {
  const b = BigInt(base);
  let v = 0n;
  for (const ch of str.toLowerCase()) {
    let d;
    if (ch >= '0' && ch <= '9') d = BigInt(ch.charCodeAt(0) - 48);
    else d = BigInt(ch.charCodeAt(0) - 87); // 'a'->10
    v = v * b + d;
  }
  return v;
}

function gcdBig(a, b) {
  a = a < 0n ? -a : a;
  b = b < 0n ? -b : b;
  while (b) [a, b] = [b, a % b];
  return a;
}

// Rational number as {num: BigInt, den: BigInt} with den>0, reduced
function R(num, den = 1n) {
  if (den === 0n) throw new Error('Zero denominator');
  let n = num, d = den;
  if (d < 0n) { n = -n; d = -d; }
  const g = gcdBig(n, d);
  return { num: n / g, den: d / g };
}
function rAdd(a, b) { return R(a.num * b.den + b.num * a.den, a.den * b.den); }
function rMul(a, b) { return R(a.num * b.num, a.den * b.den); }
function rDiv(a, b) { return R(a.num * b.den, a.den * b.num); }

function modNorm(a, p) { a %= p; return a < 0n ? a + p : a; }
function modInv(a, p) {
  // Fermat's little theorem; p must be prime
  let base = modNorm(a, p);
  if (base === 0n) throw new Error('Non-invertible element');
  let e = p - 2n, res = 1n;
  while (e > 0n) {
    if (e & 1n) res = (res * base) % p;
    base = (base * base) % p;
    e >>= 1n;
  }
  return res;
}

// Lagrange interpolation at x=0
// points: [{x: Number, y: BigInt}]
function lagrangeAtZero(points, prime = null) {
  const t = points.length;
  if (prime) {
    const p = BigInt(prime);
    let secret = 0n;
    for (let j = 0; j < t; j++) {
      const xj = BigInt(points[j].x);
      const yj = modNorm(points[j].y, p);
      let num = 1n;
      let den = 1n;
      for (let m = 0; m < t; m++) {
        if (m === j) continue;
        const xm = BigInt(points[m].x);
        num = (num * (-xm)) % p;                 // (0 - xm)
        den = (den * (xj - xm)) % p;             // (xj - xm)
      }
      const lj = (num * modInv(den, p)) % p;
      secret = (secret + yj * lj) % p;
    }
    return modNorm(secret, p); // BigInt in [0, p-1]
  } else {
    // Exact rationals (no modulus)
    let total = R(0n, 1n);
    for (let j = 0; j < t; j++) {
      const xj = BigInt(points[j].x);
      const yj = points[j].y;
      let num = R(1n, 1n);
      let den = R(1n, 1n);
      for (let m = 0; m < t; m++) {
        if (m === j) continue;
        const xm = BigInt(points[m].x);
        num = rMul(num, R(-xm, 1n));             // (0 - xm)
        den = rMul(den, R(xj - xm, 1n));         // (xj - xm)
      }
      const lj = rDiv(num, den);
      total = rAdd(total, rMul(R(yj, 1n), lj));
    }
    // Expect integer secret → denominator should be 1
    if (total.den !== 1n) {
      // Still return the exact rational; caller can decide
      return total; // {num, den}
    }
    return total.num; // BigInt
  }
}

// ---- Main ----
const raw = JSON.parse(readFileSync(FILE, 'utf8'));
const { n, k } = raw.keys;

// Collect (x, y) shares and convert y from base → BigInt
const shares = Object.entries(raw)
  .filter(([key]) => key !== 'keys')
  .map(([xStr, obj]) => ({
    x: parseInt(xStr, 10),
    y: parseInBase(obj.value, parseInt(obj.base, 10))
  }))
  .sort((a, b) => a.x - b.x);

// Pick any k shares (here: the first k by x). For true Shamir, any k should work modulo p.
const subset = shares.slice(0, k);

if (PRIME) {
  const c = lagrangeAtZero(subset, PRIME);
  console.log('Recovered secret c (mod p):', c.toString());
} else {
  const c = lagrangeAtZero(subset, null);
  if (typeof c === 'bigint') {
    console.log('Recovered secret c (integer, no modulus):', c.toString());
  } else {
    console.log(`Recovered secret c as rational (no modulus): ${c.num.toString()} / ${c.den.toString()}`);
  }
}

// Optional: uncomment to test multiple k-subsets and see if they agree (requires a modulus).
// const chooseK = (arr, k) => {
//   const res = [];
//   function rec(start, comb) {
//     if (comb.length === k) { res.push(comb.slice()); return; }
//     for (let i = start; i < arr.length; i++) {
//       comb.push(arr[i]); rec(i + 1, comb); comb.pop();
//     }
//   }
//   rec(0, []);
//   return res;
// };
// if (PRIME) {
//   const sets = chooseK(shares, k).slice(0, 20); // sample 20 subsets
//   const vals = sets.map(s => lagrangeAtZero(s, PRIME).toString());
//   console.log('Sampled subset results mod p:', new Set(vals).size, 'distinct values');
// }
