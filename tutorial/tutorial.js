// GivDot Tutorial JavaScript

// Active link handling for navigation
(function initNavigation() {
  const links = Array.from(document.querySelectorAll('nav a'));
  const sections = links.map(a => document.querySelector(a.getAttribute('href')));

  const setActive = () => {
    const y = window.scrollY + 120;
    let idx = 0;
    sections.forEach((sec, i) => {
      if (sec && sec.offsetTop <= y) idx = i;
    });
    links.forEach((a, i) => a.classList.toggle('active', i === idx));
  };

  document.addEventListener('scroll', setActive, {passive: true});
  setActive();
})();

// Copy to clipboard for code blocks
(function initCopyButtons() {
  document.querySelectorAll('button[data-copy]').forEach(btn => {
    btn.addEventListener('click', () => {
      const id = btn.getAttribute('data-copy');
      const el = document.getElementById(id);
      if (!el) return;

      const text = el.innerText.replace(/\n+$/, '\n');
      navigator.clipboard.writeText(text).then(() => {
        const old = btn.textContent;
        btn.textContent = 'Copied';
        setTimeout(() => btn.textContent = old, 900);
      });
    });
  });
})();
