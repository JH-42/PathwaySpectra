(() => {
  if (location.origin !== "https://jh-42.github.io" ||
      !location.pathname.startsWith("/PathwaySpectra/") ||
      window.top !== window || document.documentElement.hasAttribute("data-tutorial-views")) return;
  document.documentElement.setAttribute("data-tutorial-views", "");

  function eyeIcon() {
    const svg = name => document.createElementNS("http://www.w3.org/2000/svg", name);
    const icon = svg("svg");
    icon.setAttribute("aria-hidden", "true");
    icon.setAttribute("viewBox", "0 0 24 24");
    const eye = svg("path");
    eye.setAttribute("d", "M2 12Q6.3 4.9 12 4.9T22 12Q17.7 19.1 12 19.1T2 12Z");
    const pupil = svg("circle");
    pupil.setAttribute("cx", "12");
    pupil.setAttribute("cy", "12");
    pupil.setAttribute("r", "3.2");
    icon.append(eye, pupil);
    return icon;
  }

  function showViews(value) {
    const zh = /^zh(?:-|$)/i.test(document.documentElement.lang);
    const line = document.createElement("p");
    line.className = "tutorial-views";
    line.title = zh ? "在线教程总浏览次数，由 Abacus 提供" : "Total online tutorial views, provided by Abacus";
    const label = document.createElement("span");
    const count = document.createElement("strong");
    count.textContent = value.toLocaleString("en-US");
    if (zh) label.append("教程总浏览量\u2002", count, " 次");
    else label.append(count, " tutorial views");
    line.append(eyeIcon(), label);
    (document.querySelector("footer") || document.body).append(line);
  }

  async function countView() {
    if (document.visibilityState !== "visible") return;
    document.removeEventListener("visibilitychange", countView);
    const controller = new AbortController();
    const timer = setTimeout(() => controller.abort(), 5000);
    try {
      const response = await fetch("https://abacus.jasoncameron.dev/hit/jh-42.github.io/pathwayspectra-tutorial-v1", {
        credentials: "omit",
        referrerPolicy: "no-referrer",
        cache: "no-store",
        redirect: "error",
        signal: controller.signal
      });
      if (!response.ok) return;
      const { value } = await response.json();
      if (Number.isSafeInteger(value) && value > 0) showViews(value);
    } catch {
      // Leave the page unchanged when the counter is unavailable.
    } finally {
      clearTimeout(timer);
    }
  }

  if (document.visibilityState === "visible") countView();
  else document.addEventListener("visibilitychange", countView);
})();
