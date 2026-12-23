// Three independent 100-unit intervals, matching the peak-shift case in Studio.
const slider = document.getElementById("overlap");
function updatePreview() {
  const cutoff = Number(slider.value);
  let matches = 0;
  for (const bar of document.querySelectorAll("[data-shift]")) {
    const shift = Number(bar.dataset.shift);
    bar.style.setProperty("--offset", shift * 0.6 + "%");
    const missed = 100 - shift < cutoff;
    bar.classList.toggle("miss", missed);
    if (!missed) matches++;
  }
  document.getElementById("score-a").textContent = (matches / 3).toFixed(2);
  document.getElementById("overlap-value").textContent = cutoff + "%";
  document.getElementById("explore-peak").href = "studio.html?overlap=" + cutoff + "#peak-shift";
}
slider.addEventListener("input", updatePreview);
updatePreview();
