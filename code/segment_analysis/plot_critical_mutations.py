#!/usr/bin/env python3
import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.patheffects as pe
from matplotlib.colors import ListedColormap, BoundaryNorm, to_rgba
import matplotlib.lines as mlines

MARKER_GROUPS = [
    (
        "Polymerase & Mammalian Adaptation",
        "#EFF6FF",
        "#1D4ED8",
        [
            "PB2:E627K", "PB2:D701N", "PB2:Q591K", "PB2:G590S",
            "PB2:T271A", "PB2:K702R", "PA:T97I", "PA:N383D", "PA:S421I",
        ],
    ),
    (
        "Receptor\nBinding",
        "#ECFDF5",
        "#047857",
        [
            "HA1-5:S223R", "HA1-5:T156A",
        ],
    ),
    (
        "Virulence & Host Response",
        "#FFF7ED",
        "#C2410C",
        [
            "PB1-F2:N66S", "NP:A184K", "M1:N30D",
            "NS-1:P42S", "NS-1:A53D", "NS-1:D74N", "NS-1:D171Y",
        ],
    ),
    (
        "Antiviral\nResistance",
        "#FAF5FF",
        "#7E22CE",
        [
            "NA-1:H275Y", "M2:S31N", "PA:I38T",
        ],
    ),
]

CRITICAL_MARKERS = [m for _, _, _, grp in MARKER_GROUPS for m in grp]

GEO_COLOR_MAP = {
    "flu_costa": "#8B0000",   # Dark Red (matches panel_type_colors in tree_aesthetics.R)
    "flu_sierra": "#00008B",
    "flu_amazonia": "#008000",
    "Peru": "#A34700",
    "Chile": "#1E88E5",
    "Argentina": "#29B6F6",
    "Uruguay": "#00897B",
    "Brazil": "#B58900",
    "Colombia": "#E91E63",
    "Venezuela": "#8D6E63",
    "Bolivia": "#5E35B1",
    "Antarctica": "#B0BEC5",
    "Falkland Islands": "#CCCCCC",
    "USA": "#B3B3B3",
    "default_accent": "#E11D48"
}

HOST_COLOR_MAP = {
    "domesticated bird": "#F59E0B", # Amber
    "wild bird": "#10B981",         # Emerald Green
    "mammal": "#EC4899",            # Pink
    "unknown": "#999999"            
}

def get_geo_color(meta_row):
    country = meta_row.get('country', '')
    role = meta_row.get('expected_role', '')
    if country == 'Ecuador':
        if role in GEO_COLOR_MAP:
            return GEO_COLOR_MAP[role]
        return GEO_COLOR_MAP["default_accent"]
    elif country in GEO_COLOR_MAP:
        return GEO_COLOR_MAP[country]
    else:
        return GEO_COLOR_MAP["default_accent"]

def get_host_color(meta_row):
    htype = str(meta_row.get('host_type', '')).lower()
    if 'domesticated bird' in htype:
        return HOST_COLOR_MAP['domesticated bird']
    elif 'wild bird' in htype:
        return HOST_COLOR_MAP['wild bird']
    elif 'mammal' in htype:
        return HOST_COLOR_MAP['mammal']
    else:
        return HOST_COLOR_MAP['unknown']

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutations_tsv", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--out_png", required=True)
    parser.add_argument("--out_list", required=True)
    args = parser.parse_args()

    df_muts = pd.read_csv(args.mutations_tsv, sep="\t")
    df_muts.set_index("Sample", inplace=True)
    
    meta = pd.read_csv(args.metadata, sep="\t" if args.metadata.endswith(".tsv") else ",")
    meta.set_index("file_name", inplace=True)
    
    valid_samples = [s for s in df_muts.index if s in meta.index]
    
    meta_valid = meta.loc[valid_samples]
    meta_ecuador = meta_valid[meta_valid['country'] == 'Ecuador']
    
    ecuador_sierra = meta_ecuador[meta_ecuador['expected_role'] == 'flu_sierra'].index.tolist()
    ecuador_costa = meta_ecuador[meta_ecuador['expected_role'] == 'flu_costa'].index.tolist()
    ecuador_amazonia = meta_ecuador[meta_ecuador['expected_role'] == 'flu_amazonia'].index.tolist()
    ecuador_other = meta_ecuador[~meta_ecuador['expected_role'].isin(['flu_sierra', 'flu_costa', 'flu_amazonia'])].index.tolist()
    
    ecuador_ids = ecuador_sierra + ecuador_costa + ecuador_amazonia + ecuador_other
    
    # Closest Peruvian avian sister samples corresponding to the BEAST MCC introduction nodes:
    # - Jump 1 (node 241, Peru | dom. bird -> Sierra): EPI_ISL_17660070 (chicken, 2022-11-11)
    # - Jump 2 (node 452, Peru | wild bird -> Coastal): EPI_ISL_20359491 (Phalacrocorax bougainvillii, 2023-02-20)
    # - Jump 3 (node 463, Peru | wild bird -> Coastal): EPI_ISL_17777533 (peruvian_booby, 2023-04-12)
    # - Jump 4 (node 469, Peru | wild bird -> Coastal): EPI_ISL_17777529 (peruvian_booby sister tip, 2023-03-17)
    # - Jumps 5+6 (node 484, Peru | dom. bird -> Sierra & Coastal): EPI_ISL_17805992 (chicken, 2022-12-03)
    avian_ancestors = [
        "EPI_ISL_17660070",
        "EPI_ISL_20359491",
        "EPI_ISL_17777533",
        "EPI_ISL_17777529",
        "EPI_ISL_17805992"
    ]
    # South American avian clade 2.3.4.4b contextual sequences carrying the PA:I38T baloxavir-resistance marker:
    # - EPI_ISL_19131167: band-tailed gull, Antofagasta, Chile (2022-12-19)
    # - EPI_ISL_20386309 & EPI_ISL_20386310: chickens, Argentina (2025-08-30)
    pa_i38t_avian_context = [
        "EPI_ISL_19131167",
        "EPI_ISL_20386309",
        "EPI_ISL_20386310"
    ]
    country_order = ["Peru", "Chile", "Argentina", "Uruguay", "Brazil"]
    sa_mammals_df = meta_valid[
        (meta_valid['host_type'].str.contains('mammal', case=False, na=False)) &
        (meta_valid['country'] != 'USA') &
        (meta_valid['country'] != 'Ecuador')
    ].copy()
    sa_mammals_df['_country_rank'] = sa_mammals_df['country'].apply(
        lambda c: (country_order.index(c), c) if c in country_order else (len(country_order), str(c))
    )
    sa_mammals = sa_mammals_df.sort_values('_country_rank', kind='stable').index.tolist()
    jump_ids = avian_ancestors + pa_i38t_avian_context + sa_mammals
    
    seen = set()
    jump_ids_uniq = [x for x in jump_ids if not (x in seen or seen.add(x))]
    
    all_ids = ecuador_ids + [j for j in jump_ids_uniq if j in meta.index]
    
    if not all_ids:
        return
        
    available_markers = [m for m in CRITICAL_MARKERS if m in df_muts.columns]

    missing_alpha = 0.55
    cmap_colors = ['#FFFFFF', to_rgba('#CBD5E1', alpha=missing_alpha), '#1D4ED8', '#FEF3C7'] 
    
    state_matrix = pd.DataFrame(0, index=all_ids, columns=available_markers)
    val_matrix = df_muts.loc[all_ids, available_markers].copy()
    
    geo_colors = []
    host_colors = []

    for sample in all_ids:
        geo_colors.append(get_geo_color(meta.loc[sample]))
        host_colors.append(get_host_color(meta.loc[sample]))
        
        for col in available_markers:
            gene, mut = col.split(":")
            ref_aa, alt_aa = mut[0], mut[-1]
            aa = str(val_matrix.loc[sample, col]).upper().strip()
            
            if aa == alt_aa:
                state_matrix.loc[sample, col] = 2
            elif aa in ['?', '-', 'X', 'NAN', '']:
                state_matrix.loc[sample, col] = 1 
                val_matrix.loc[sample, col] = ''
            elif aa == ref_aa:
                state_matrix.loc[sample, col] = 0
            else:
                state_matrix.loc[sample, col] = 3

    n_rows, n_cols = state_matrix.shape
    
    fig_w = max(60, 5.0 * n_cols + 20.0) 
    fig_h = max(42, 0.75 * n_rows + 15.0)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=100)

    cmap = ListedColormap(cmap_colors)
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap.N)
    
    # Razor thin left margin!
    LEFT_B = -2.0 
    
    ax.imshow(state_matrix.values, aspect='auto', cmap=cmap, norm=norm, extent=[-0.5, n_cols - 0.5, n_rows - 0.5, -0.5])
    ax.set_xlim(LEFT_B, n_cols - 0.5)
    
    # Header room for functional group banners + main title; bottom room for 2-line marker names
    ax.set_ylim(n_rows + 2.5, -6.2)

    for i in range(n_rows):
        for j in range(n_cols):
            state = state_matrix.iat[i, j]
            aa = val_matrix.iat[i, j]
            color = 'white' if state == 2 else '#1F2933'
            ax.text(j, i + 0.05, aa, ha='center', va='center', fontsize=45, color=color, fontweight='bold')

    # Mutation Names centered perfectly in their 3-unit tall box (y = n_rows + 1.0)
    for j, col in enumerate(state_matrix.columns):
        label = col.replace(":", "\n")
        ax.text(j, n_rows + 1.0, label, ha='center', va='center', fontsize=52, color='#1F2933', fontweight='bold')

    # Compute active functional group spans over available_markers
    group_spans = []
    col_cursor = 0
    for grp_title, grp_fill, grp_accent, grp_markers in MARKER_GROUPS:
        present = [m for m in grp_markers if m in available_markers]
        if present:
            start_idx = col_cursor
            end_idx = col_cursor + len(present) - 1
            group_spans.append((grp_title, grp_fill, grp_accent, start_idx, end_idx))
            col_cursor += len(present)

    grid_lw = 1.5
    ax.plot([LEFT_B, LEFT_B], [-4.2, n_rows - 0.5], color='black', linewidth=grid_lw, clip_on=False, zorder=5) 
    # Extended right wall from group header down to +2.5
    ax.plot([n_cols - 0.5, n_cols - 0.5], [-4.2, n_rows + 2.5], color='black', linewidth=grid_lw, clip_on=False, zorder=5) 

    ax.plot([LEFT_B, n_cols - 0.5], [-0.55, -0.55], color='black', linewidth=7, clip_on=False, zorder=9)
    ax.plot([LEFT_B, n_cols - 0.5], [-4.2, -4.2], color='black', linewidth=5, clip_on=False, zorder=9)

    for r in range(n_rows + 1):
        ax.plot([LEFT_B, n_cols - 0.5], [r - 0.5, r - 0.5], color='black', linewidth=grid_lw, clip_on=False, zorder=4)
        
    # Bottom closing line moved to +2.5
    ax.plot([-0.5, n_cols - 0.5], [n_rows + 2.5, n_rows + 2.5], color='black', linewidth=grid_lw, clip_on=False, zorder=4)
        
    # Vertical grid extending down to +2.5
    for c in range(n_cols):
        ax.plot([c - 0.5, c - 0.5], [-0.5, n_rows + 2.5], color='black', linewidth=grid_lw, clip_on=False, zorder=4)

    # Functional category header banners and bold inter-group vertical dividers
    sample_hdr = mpatches.Rectangle((LEFT_B, -4.2), abs(LEFT_B) - 0.5, 3.65, facecolor='#F8FAFC', edgecolor='none', clip_on=False, zorder=2)
    ax.add_patch(sample_hdr)
    ax.text((LEFT_B - 0.5) / 2.0, -2.35, "Sample", ha='center', va='center', fontsize=66, fontweight='bold', color='#1F2933', zorder=10)
    ax.plot([-0.5, -0.5], [-4.2, n_rows + 2.5], color='black', linewidth=5, clip_on=False, zorder=9)

    for k, (grp_title, grp_fill, grp_accent, start_idx, end_idx) in enumerate(group_spans):
        x0 = start_idx - 0.5
        x1 = end_idx + 0.5
        rect_hdr = mpatches.Rectangle((x0, -4.2), x1 - x0, 3.65, facecolor=grp_fill, edgecolor='none', clip_on=False, zorder=2)
        ax.add_patch(rect_hdr)
        # Colored top accent strip for each functional category
        ax.plot([x0, x1], [-4.2, -4.2], color=grp_accent, linewidth=12, solid_capstyle='butt', clip_on=False, zorder=10)
        # Category title centered inside banner
        ax.text((x0 + x1) / 2.0, -2.35, grp_title, ha='center', va='center', fontsize=52, fontweight='bold', color='#0F172A', linespacing=1.1, zorder=10)
        if k > 0:
            ax.plot([x0, x0], [-4.2, n_rows + 2.5], color='#0F172A', linewidth=6.0, clip_on=False, zorder=9)

    ax.text((n_cols - 1) / 2.0, -5.25, "Critical Molecular Signatures by Functional Category", ha='center', va='center', fontsize=76, fontweight='bold', color='#1F2933', clip_on=False)

    idx_split = len(ecuador_ids)
    if idx_split > 0 and idx_split < n_rows:
        ax.plot([LEFT_B, n_cols - 0.5], [idx_split - 0.5, idx_split - 0.5], color='black', linewidth=6, clip_on=False, zorder=10)

    for i, (sample, g_color, h_color) in enumerate(zip(all_ids, geo_colors, host_colors)):
        width = abs(LEFT_B) - 0.5
        rect = mpatches.Rectangle((LEFT_B, i - 0.5), width, 1.0, color=h_color, alpha=0.30, clip_on=False, zorder=0)
        ax.add_patch(rect)
        
        txt = ax.text(-0.7, i + 0.05, sample, ha='right', va='center', fontsize=40, color=g_color, fontweight='bold', clip_on=False, zorder=3)
        if g_color == GEO_COLOR_MAP['Brazil']:
            txt.set_path_effects([pe.withStroke(linewidth=1.5, foreground='#333333'), pe.Normal()])
        
        if sample in avian_ancestors:
            ax.text(-0.4, i + 0.28, "*", ha='center', va='center', fontsize=85, color='red', fontweight='bold', clip_on=False, zorder=6)
        else:
            host_str = str(meta.loc[sample, 'host']).lower()
            htype_str = str(meta.loc[sample, 'host_type']).lower()
            if 'human' in host_str or 'human' in htype_str:
                ax.text(-0.4, i + 0.28, "*", ha='center', va='center', fontsize=85, color='black', fontweight='bold', clip_on=False, zorder=6)
            elif any(tok in host_str for tok in ('sea_lion', 'sea lion', 'otaria', 'fur_seal', 'fur seal', 'arctocephalus', 'pinniped')):
                ax.text(-0.4, i + 0.28, "*", ha='center', va='center', fontsize=85, color='#F59E0B', fontweight='bold', clip_on=False, zorder=6)

    ax.set_xticks([])
    ax.set_yticks([]) 
    ax.axis('off') 

    geo_legend_entries = [
        ('Ecuador (Andean)', GEO_COLOR_MAP['flu_sierra']),
        ('Ecuador (Coastal)', GEO_COLOR_MAP['flu_costa']),
        ('Ecuador (Amazonian)', GEO_COLOR_MAP['flu_amazonia']),
        ('Peru', GEO_COLOR_MAP['Peru']),
        ('Chile', GEO_COLOR_MAP['Chile']),
        ('Argentina', GEO_COLOR_MAP['Argentina']),
        ('Uruguay', GEO_COLOR_MAP['Uruguay']),
        ('Brazil', GEO_COLOR_MAP['Brazil']),
    ]
    geo_handles = [mpatches.Patch(color='none', label=lbl) for lbl, _ in geo_legend_entries]
    host_handles = [
        mpatches.Patch(color=HOST_COLOR_MAP['domesticated bird'], label='Domesticated Bird'),
        mpatches.Patch(color=HOST_COLOR_MAP['wild bird'], label='Wild Bird'),
        mpatches.Patch(color=HOST_COLOR_MAP['mammal'], label='Mammal'),
        mpatches.Patch(color=HOST_COLOR_MAP['unknown'], label='Unknown')
    ]
    ast_handles = [
        mlines.Line2D([], [], color='none', marker='*', markerfacecolor='red', markeredgecolor='none', markersize=80, label='Avian Intro. Ancestor'),
        mlines.Line2D([], [], color='none', marker='*', markerfacecolor='#F59E0B', markeredgecolor='none', markersize=80, label='Sea Lion / Otariid'),
        mlines.Line2D([], [], color='none', marker='*', markerfacecolor='black', markeredgecolor='none', markersize=80, label='Human Host'),
        mpatches.Patch(color='none', label=''),
        mpatches.Patch(color='#1D4ED8', label='Target Mutation'),
        mpatches.Patch(facecolor='#FEF3C7', edgecolor='#D97706', linewidth=1.5, label='Other Substitution'),
        mpatches.Patch(facecolor='#FFFFFF', edgecolor='#94A3B8', linewidth=1.5, label='Baseline / WT'),
        mpatches.Patch(facecolor=to_rgba('#CBD5E1', alpha=missing_alpha), edgecolor='#94A3B8', linewidth=1.5, label='Missing Data')
    ]

    leg1 = ax.legend(handles=geo_handles, loc='upper center', bbox_to_anchor=(0.17, -0.01), ncol=3, frameon=False, fontsize=85, title="Location", title_fontproperties={'weight':'bold', 'size':80}, alignment='left', handlelength=0, handletextpad=0.1, columnspacing=0.6, labelspacing=0.05, borderpad=0.0)
    for text, (_, color) in zip(leg1.get_texts(), geo_legend_entries):
        text.set_color(color)
        text.set_fontweight('bold')
        if color == GEO_COLOR_MAP['Brazil']:
            text.set_path_effects([pe.withStroke(linewidth=2.0, foreground='#333333'), pe.Normal()])
    
    leg2 = ax.legend(handles=host_handles, loc='upper center', bbox_to_anchor=(0.49, -0.01), ncol=1, frameon=False, fontsize=85, title="Host Type", title_fontproperties={'weight':'bold', 'size':80}, alignment='left', handletextpad=0.2, labelspacing=0.05, borderpad=0.0)
    leg3 = ax.legend(handles=ast_handles, loc='upper center', bbox_to_anchor=(0.82, -0.01), ncol=2, frameon=False, fontsize=85, title="Markers", title_fontproperties={'weight':'bold', 'size':80}, alignment='left', handletextpad=0.2, columnspacing=0.6, labelspacing=0.05, borderpad=0.0)
    
    ax.add_artist(leg1)
    ax.add_artist(leg2)

    fig.tight_layout()
    fig.subplots_adjust(bottom=0.15, left=0.05, top=0.95, right=0.95) 
    fig.savefig(args.out_png, bbox_inches='tight', bbox_extra_artists=(leg1, leg2, leg3), pad_inches=0.4, facecolor='white')
    
    # Also save as SVG for the journal submission
    out_svg = args.out_png.replace('.png', '.svg')
    fig.savefig(out_svg, bbox_inches='tight', bbox_extra_artists=(leg1, leg2, leg3), pad_inches=0.4, facecolor='white')

    # 6. Escribir la lista de marcadores al archivo de salida agrupada por categoría funcional
    with open(args.out_list, "w") as f:
        f.write(f"Critical Molecular Signatures Assessed ({len(CRITICAL_MARKERS)} markers):\n")
        f.write("====================================================\n")
        for grp_title, _, _, grp_markers in MARKER_GROUPS:
            clean_title = grp_title.replace("\n", " ")
            f.write(f"\n[{clean_title}]\n")
            for marker in grp_markers:
                f.write(f"- {marker}\n")

if __name__ == '__main__':
    main()
