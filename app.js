/**
 * App Main Entrypoint
 * Bootstraps the application by loading configuration files and initialising modules.
 */

import { bootstrapUI } from './js/ui.js';

document.addEventListener('DOMContentLoaded', () => {
  // Initialize Lucide iconography globally
  if (window.lucide) {
    window.lucide.createIcons();
  }

  // Load datasets asynchronously
  Promise.all([
    fetch('./data/mutations.json').then(res => {
      if (!res.ok) throw new Error("Failed to load mutations database.");
      return res.json();
    }),
    fetch('./data/genes.json').then(res => {
      if (!res.ok) throw new Error("Failed to load gene metadata configurations.");
      return res.json();
    })
  ])
  .then(([mutations, genes]) => {
    console.log("Computational genomics database loaded successfully.");
    console.log(`Loaded ${mutations.length} clinical variants across ${Object.keys(genes).length} target genes.`);
    
    // Start UI orchestrations
    bootstrapUI(mutations, genes);
    
    // Refresh icons inside dynamically updated nodes if needed
    if (window.lucide) {
      window.lucide.createIcons();
    }
  })
  .catch(err => {
    console.error("Initialization failure:", err);
    
    // Display error message to user in case of files missing
    const root = document.querySelector('.app-container');
    if (root) {
      root.innerHTML = `
        <div style="text-align: center; padding: 60px 20px; font-family: sans-serif; color: #f43f5e;">
          <h2 style="font-size: 1.8rem; margin-bottom: 15px;">Database Load Error</h2>
          <p style="color: #94a3b8; font-size: 1rem; max-width: 500px; margin: 0 auto 30px;">
            The application was unable to fetch its computational datasets. Ensure the python server is running and local files are placed in their respective locations.
          </p>
          <code style="background: rgba(0,0,0,0.3); padding: 8px 16px; border-radius: 4px; font-family: monospace; font-size: 0.85rem;">
            ${err.message}
          </code>
        </div>
      `;
    }
  });
});
