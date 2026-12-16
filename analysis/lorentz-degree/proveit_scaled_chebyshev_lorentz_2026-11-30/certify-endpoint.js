const scale = 10n ** 120n;
const xLower = 1165177941616912n * (scale / 10n ** 15n);
const xUpper = 1165177941616914n * (scale / 10n ** 15n);
function floor(a, b) {
  const q = a / b;
  return a < 0n && a % b !== 0n ? q - 1n : q;
}
function ceil(a, b) { return -floor(-a, b); }
const factorial = [1n];
for (let i = 1; i <= 260; i++) {
  factorial.push(factorial.at(-1) * BigInt(i));
}
const a = [];
for (let l = 0; l < 50; l++) {
  let lower = 0n;
  let upper = 0n;
  let binomial = 1n;
  for (let r = 0; r <= 81; r++) {
    const num = scale * binomial * 2n ** BigInt(r);
    const den = factorial[2 * (l + r)];
    if (r <= 80) {
      lower += floor(num, den);
      upper += ceil(num, den);
    } else {
      upper += 2n * ceil(num, den);
    }
    binomial = binomial * BigInt(l + r + 1) / BigInt(r + 1);
  }
  const multiplier = (-4n) ** BigInt(l);
  a.push(multiplier >= 0n
    ? [multiplier * lower, multiplier * upper]
    : [multiplier * upper, multiplier * lower]);
}
function evaluate(j, xl, xu) {
  let lo = 0n;
  let hi = 0n;
  for (let l = j; l >= 0; l--) {
    const products = [lo * xl, lo * xu, hi * xl, hi * xu]
      .sort((u, v) => u < v ? -1 : u > v ? 1 : 0);
    const falling = factorial[j] / factorial[j - l];
    lo = floor(products[0], scale) + falling * a[l][0];
    hi = ceil(products[3], scale) + falling * a[l][1];
  }
  return [lo, hi];
}
const [rootLower] = evaluate(2, xLower, xLower);
const [, rootUpper] = evaluate(2, xUpper, xUpper);
if (rootLower <= -2n * scale || rootUpper >= -2n * scale) {
  throw Error("Failed root bracket");
}
let worstLower = 0n;
let worstIndex = -1;
for (let j = 0; j < 50; j++) {
  if (j === 2) continue;
  const [lo] = evaluate(j, xLower, xUpper);
  if (lo <= -182n * scale / 100n) {
    throw Error("Failed positivity at index " + j);
  }
  if (lo < worstLower) {
    worstLower = lo;
    worstIndex = j;
  }
}
const display = n => Number(n) / Number(scale);
console.log({
  checked: 49,
  worstIndex,
  worstLower: display(worstLower),
  leftRootBound: display(rootLower + 2n * scale),
  rightRootBound: display(rootUpper + 2n * scale)
});

