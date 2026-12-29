"""Interactive 3Dmol.js HTML generator for visualizing antibody CDRs and exposed chemical liabilities."""

from __future__ import annotations

import json
from typing import List

from .liabilities import LiabilityHit
from .pdb_loader import ParsedAntibody


def build_3dmol_html(
    pdb_text: str,
    antibody: ParsedAntibody,
    liabilities: List[LiabilityHit],
    show_surface: bool = False,
    show_labels: bool = True,
    height_px: int = 540,
) -> str:
    """Return a self-contained HTML snippet rendering the Fab/Fv in 3Dmol.js with CDR and liability highlights."""
    h_chain = antibody.heavy.chain_id
    l_chain = antibody.light.chain_id

    h_cdr_res = sorted({s.pdb_resseq for s in antibody.heavy.surfaces if s.region.startswith("CDR-")})
    l_cdr_res = sorted({s.pdb_resseq for s in antibody.light.surfaces if s.region.startswith("CDR-")})

    # Separate Critical/High exposed liabilities vs Moderate
    crit_sites = [h for h in liabilities if h.risk_tier == "Critical"]
    high_sites = [h for h in liabilities if h.risk_tier == "High"]

    def _sites_payload(items: List[LiabilityHit]) -> List[dict]:
        seen = set()
        out = []
        for h in items:
            key = (h.chain_id, h.pdb_resseq)
            if key in seen:
                continue
            seen.add(key)
            out.append(
                {
                    "chain": h.chain_id,
                    "resi": h.pdb_resseq,
                    "label": f"{h.site_label.split(' ')[0]} [{h.category[:4]}]",
                    "tier": h.risk_tier,
                }
            )
        return out

    crit_json = json.dumps(_sites_payload(crit_sites))
    high_json = json.dumps(_sites_payload(high_sites))
    pdb_json = json.dumps(pdb_text)
    h_cdr_json = json.dumps(h_cdr_res)
    l_cdr_json = json.dumps(l_cdr_res)

    surface_js = (
        f"""
        viewer.addSurface($3Dmol.SurfaceType.VDW, {{
            opacity: 0.22,
            color: '#e2e8f0'
        }}, {{}});
        """
        if show_surface
        else ""
    )

    labels_js = (
        """
        const addSiteLabels = (sites, bgColor) => {
            sites.forEach(s => {
                viewer.addLabel(s.label, {
                    fontSize: 11,
                    fontColor: '#ffffff',
                    backgroundColor: bgColor,
                    backgroundOpacity: 0.88,
                    borderRadius: 4,
                    inFront: true
                }, {chain: s.chain, resi: s.resi, atom: 'CA'});
            });
        };
        addSiteLabels(critSites, '#dc2626');
        addSiteLabels(highSites, '#d97706');
        """
        if show_labels
        else ""
    )

    return f"""
    <!DOCTYPE html>
    <html>
    <head>
      <meta charset="utf-8" />
      <script src="https://3Dmol.org/build/3Dmol-min.js"></script>
      <style>
        body {{ margin: 0; padding: 0; overflow: hidden; background: #0f172a; font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif; }}
        #viewer-wrap {{ position: relative; width: 100%; height: {height_px}px; }}
        #viewer {{ width: 100%; height: 100%; }}
        .legend {{
          position: absolute; bottom: 12px; left: 12px; z-index: 20;
          background: rgba(15, 23, 42, 0.86); color: #f8fafc;
          padding: 7px 11px; border-radius: 8px; font-size: 11.5px;
          border: 1px solid rgba(148, 163, 184, 0.25);
          display: flex; gap: 10px; flex-wrap: wrap; max-width: 58%;
        }}
        .dot {{ display: inline-block; width: 9px; height: 9px; border-radius: 50%; margin-right: 4px; vertical-align: middle; }}
        .controls {{
          position: absolute; bottom: 12px; right: 12px; z-index: 20;
          display: flex; gap: 6px; align-items: center;
          background: rgba(15, 23, 42, 0.88);
          padding: 6px 8px; border-radius: 10px;
          border: 1px solid rgba(148, 163, 184, 0.30);
          backdrop-filter: blur(6px);
        }}
        .ctrl-btn {{
          background: rgba(30, 41, 59, 0.95); color: #f8fafc;
          border: 1px solid rgba(148, 163, 184, 0.35);
          border-radius: 7px; padding: 5px 10px;
          font-size: 12.5px; font-weight: 600; cursor: pointer;
          transition: background 0.15s, border-color 0.15s;
          user-select: none;
        }}
        .ctrl-btn:hover {{ background: #0d9488; border-color: #14b8a6; }}
        .ctrl-btn.active {{ background: #0d9488; border-color: #2dd4bf; color: #ffffff; }}
      </style>
    </head>
    <body>
      <div id="viewer-wrap">
        <div id="viewer"></div>
        <div class="legend">
          <span><span class="dot" style="background:#3b82f6;"></span>Heavy ({h_chain})</span>
          <span><span class="dot" style="background:#14b8a6;"></span>Light ({l_chain})</span>
          <span><span class="dot" style="background:#a855f7;"></span>CDR-H</span>
          <span><span class="dot" style="background:#06b6d4;"></span>CDR-L</span>
          <span><span class="dot" style="background:#ef4444;"></span>Critical</span>
          <span><span class="dot" style="background:#f59e0b;"></span>High</span>
        </div>
        <div class="controls">
          <button class="ctrl-btn" id="btn-zoom-in" title="Zoom In">＋</button>
          <button class="ctrl-btn" id="btn-zoom-out" title="Zoom Out">－</button>
          <button class="ctrl-btn" id="btn-step" title="Rotate 45°">↻ 45°</button>
          <button class="ctrl-btn" id="btn-spin" title="Toggle Auto-Rotate">⟳ Spin</button>
          <button class="ctrl-btn" id="btn-reset" title="Reset View">Reset</button>
        </div>
      </div>
      <script>
        (function() {{
          const pdbData = {pdb_json};
          const hChain = {json.dumps(h_chain)};
          const lChain = {json.dumps(l_chain)};
          const hCdrs = {h_cdr_json};
          const lCdrs = {l_cdr_json};
          const critSites = {crit_json};
          const highSites = {high_json};

          const el = document.getElementById('viewer');
          const viewer = $3Dmol.createViewer(el, {{ backgroundColor: '#0f172a' }});
          viewer.addModel(pdbData, 'pdb');

          // Base cartoon styling
          viewer.setStyle({{chain: hChain}}, {{cartoon: {{color: '#3b82f6', opacity: 0.92}}}});
          viewer.setStyle({{chain: lChain}}, {{cartoon: {{color: '#14b8a6', opacity: 0.92}}}});

          // Highlight CDR loops
          if (hCdrs.length > 0) {{
            viewer.setStyle({{chain: hChain, resi: hCdrs}}, {{cartoon: {{color: '#a855f7', thickness: 0.45}}}});
          }}
          if (lCdrs.length > 0) {{
            viewer.setStyle({{chain: lChain, resi: lCdrs}}, {{cartoon: {{color: '#06b6d4', thickness: 0.45}}}});
          }}

          // Highlight Critical liabilities as bold red spheres + sticks
          critSites.forEach(s => {{
            viewer.addStyle({{chain: s.chain, resi: s.resi}}, {{
              stick: {{color: '#ef4444', radius: 0.28}},
              sphere: {{color: '#ef4444', scale: 0.45}}
            }});
          }});

          // Highlight High liabilities as amber spheres + sticks
          highSites.forEach(s => {{
            viewer.addStyle({{chain: s.chain, resi: s.resi}}, {{
              stick: {{color: '#f59e0b', radius: 0.24}},
              sphere: {{color: '#f59e0b', scale: 0.38}}
            }});
          }});

          {surface_js}
          {labels_js}

          viewer.zoomTo();
          viewer.render();

          let spinning = false;
          const spinBtn = document.getElementById('btn-spin');
          document.getElementById('btn-zoom-in').addEventListener('click', () => viewer.zoom(1.25, 220));
          document.getElementById('btn-zoom-out').addEventListener('click', () => viewer.zoom(0.80, 220));
          document.getElementById('btn-step').addEventListener('click', () => viewer.rotate(45, 'y', 220));
          spinBtn.addEventListener('click', () => {{
            spinning = !spinning;
            viewer.spin(spinning ? 'y' : false, 1);
            spinBtn.classList.toggle('active', spinning);
            spinBtn.textContent = spinning ? '⏸ Stop' : '⟳ Spin';
          }});
          document.getElementById('btn-reset').addEventListener('click', () => {{
            spinning = false;
            viewer.spin(false);
            spinBtn.classList.remove('active');
            spinBtn.textContent = '⟳ Spin';
            viewer.zoomTo(250);
          }});
        }})();
      </script>
    </body>
    </html>
    """
