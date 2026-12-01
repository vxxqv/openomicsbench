// Canonicalize reference rows in the same Unicode code-point order as Python.
function compareIds(left, right) {
  const a = Array.from(left, (letter) => letter.codePointAt(0));
  const b = Array.from(right, (letter) => letter.codePointAt(0));
  const common = Math.min(a.length, b.length);
  for (let idx = 0; idx < common; idx += 1) {
    if (a[idx] !== b[idx]) return a[idx] - b[idx];
  }
  return a.length - b.length;
}

export async function addReceipt(report, features) {
  const rows = features.map(({feature_id, is_signal, group}) => [feature_id, is_signal, group ?? "All features"]);
  rows.sort((left, right) => compareIds(left[0], right[0]));
  const input = new TextEncoder().encode(JSON.stringify(rows));
  const digest = await globalThis.crypto.subtle.digest("SHA-256", input);
  const fingerprint = Array.from(new Uint8Array(digest), (byte) => byte.toString(16).padStart(2, "0")).join("");
  const methods = report.methods.map(({sweep, top_k, ...method}) => {
    if (!top_k) return method;
    const {boundary_score, ...shortlist} = top_k;
    return {...method, top_k: shortlist};
  });
  return {...report, schema_version: 1, truth_fingerprint_sha256: fingerprint, methods};
}
