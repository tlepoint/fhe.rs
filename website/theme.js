// Loaded in <head> so that a saved theme applies before the first paint.
(() => {
  const order = ["light", "dark", "system"];
  let theme = "system";
  try {
    theme = localStorage.getItem("theme");
  } catch {
    // Storage can be blocked. The choice then lasts until the page is closed.
  }
  if (!order.includes(theme)) theme = "system";

  const apply = () => {
    if (theme === "system") delete document.documentElement.dataset.theme;
    else document.documentElement.dataset.theme = theme;
  };
  apply();

  document.addEventListener("DOMContentLoaded", () => {
    const button = document.getElementById("theme");
    const label = () => {
      button.title = `Theme: ${theme} (click to change)`;
      button.setAttribute("aria-label", button.title);
    };
    label();
    button.hidden = false;
    button.addEventListener("click", () => {
      theme = order[(order.indexOf(theme) + 1) % order.length];
      try {
        localStorage.setItem("theme", theme);
      } catch {
        // See above.
      }
      apply();
      label();
    });
  });
})();
