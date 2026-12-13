// Load complete, integrity-checked movie assets on demand.
for (const section of document.querySelectorAll('[data-movie]')) {
  const video = section.querySelector('video');
  const play = section.querySelector('[data-play]');
  const download = section.querySelector('[data-download]');
  const status = section.querySelector('[role="status"]');
  let pending;
  async function load() {
    if (video.dataset.loaded) return;
    if (pending) return pending;
    pending = (async () => {
      play.disabled = true; download.disabled = true;
      status.textContent = 'Loading video…';
      const manifestUrl = section.dataset.movie;
      const response = await fetch(manifestUrl);
      if (!response.ok) throw new Error('Movie manifest unavailable');
      const manifest = await response.json();
      let completed = 0;
      const buffers = new Array(manifest.parts.length);
      let next = 0;
      async function worker() {
        while (next < manifest.parts.length) {
          const index = next++;
          const part = manifest.parts[index];
          const result = await fetch(new URL(part.file, new URL(manifestUrl, location.href)));
          if (!result.ok) throw new Error('Movie data unavailable');
          const data = await result.arrayBuffer();
          if (data.byteLength !== part.bytes) throw new Error('Movie data incomplete');
          buffers[index] = data; completed += data.byteLength;
          status.textContent = `Loading video… ${Math.round(100 * completed / manifest.bytes)}%`;
        }
      }
      await Promise.all(Array.from({length: Math.min(4, manifest.parts.length)}, worker));
      const blob = new Blob(buffers, {type: 'video/mp4'});
      if (blob.size !== manifest.bytes) throw new Error('Movie length mismatch');
      const digest = await crypto.subtle.digest('SHA-256', await blob.arrayBuffer());
      const hex = Array.from(new Uint8Array(digest), n => n.toString(16).padStart(2, '0')).join('');
      if (hex !== manifest.sha256) throw new Error('Movie integrity check failed');
      video.src = URL.createObjectURL(blob); video.dataset.loaded = 'true';
      video.dataset.filename = manifest.download_name;
      await new Promise((resolve, reject) => {
        video.addEventListener('loadedmetadata', resolve, {once: true});
        video.addEventListener('error', reject, {once: true}); video.load();
      });
      play.textContent = 'Play video'; play.disabled = false; download.disabled = false;
      status.textContent = 'Ready';
    })().catch(error => {
      if (video.src.startsWith('blob:')) URL.revokeObjectURL(video.src);
      video.removeAttribute('src'); delete video.dataset.loaded;
      pending = undefined; play.disabled = false; download.disabled = false;
      status.textContent = 'The video could not load. Please retry.';
      throw error;
    });
    return pending;
  }
  play.addEventListener('click', async () => {
    try { await load(); await video.play(); } catch (_) { /* visible status above */ }
  });
  download.addEventListener('click', async () => {
    try {
      await load(); const link = document.createElement('a');
      link.href = video.src; link.download = video.dataset.filename;
      document.body.appendChild(link); link.click(); link.remove();
    } catch (_) { /* visible status above */ }
  });
}
