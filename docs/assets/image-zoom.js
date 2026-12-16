(() => {
  if (!window.HTMLDialogElement || !HTMLDialogElement.prototype.showModal) return;

  for (const link of document.querySelectorAll("a[data-image-zoom]")) {
    link.addEventListener("click", event => {
      if (event.button || event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
      event.preventDefault();

      const dialog = document.createElement("dialog");
      dialog.className = "image-zoom";
      const zh = link.closest("[lang]")?.lang.startsWith("zh");
      const image = new Image();
      image.alt = link.querySelector("img")?.alt || link.textContent.trim();
      image.onload = () => {
        dialog.style.setProperty("--ratio", image.naturalWidth / image.naturalHeight);
        dialog.style.setProperty("--natural-width", image.naturalWidth + "px");
      };
      image.src = link.href;
      dialog.setAttribute("aria-label", image.alt);

      const close = document.createElement("button");
      close.type = "button";
      close.textContent = "×";
      close.setAttribute("aria-label", zh ? "关闭大图" : "Close enlarged image");
      close.addEventListener("click", () => dialog.close());

      const frame = document.createElement("div");
      frame.tabIndex = 0;
      frame.append(image);
      dialog.append(close, frame);
      dialog.addEventListener("click", e => {
        if (e.target === dialog) dialog.close();
      });
      dialog.addEventListener("close", () => {
        dialog.remove();
        link.focus({ preventScroll: true });
      });
      document.body.append(dialog);
      dialog.showModal();
    });
  }
})();
