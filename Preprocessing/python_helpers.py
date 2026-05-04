import scanpy as sc
import anndata as ad
import scvi
import re
import numpy as np
import pandas as pd
import json
import matplotlib.pyplot as plt
from scipy.stats import median_abs_deviation
import h5py


#Filtering based on median absolute deviations (MADs)
def is_outlier(adata, metric: str, nmads: int):
    M = adata.obs[metric]
    outlier = (M < np.median(M) - nmads * median_abs_deviation(M)) | (np.median(M) + nmads * median_abs_deviation(M) < M)
    return outlier

#Personalized UMAP plot
def custom_umap(adata, color, title, filepath, size = 4, legend_fontsize = 10, legend_loc = "right margin", bbox_to_anchor_x = 1):
    with plt.rc_context({'figure.figsize': (15, 15)}):
        
        ax = sc.pl.umap(adata,color=color, size=size, frameon=False, legend_fontsize=legend_fontsize, title=title, legend_loc=legend_loc, show=False)

        handles, labels = ax.get_legend_handles_labels()
        
        ax.legend(handles, labels, scatterpoints=1, fontsize=legend_fontsize, markerscale=2, bbox_to_anchor=(bbox_to_anchor_x, 0.5), bbox_transform=ax.transAxes, frameon=False)
        
        x_min, x_max = ax.get_xlim()
        y_min, y_max = ax.get_ylim()
        
        arrow_scale = 0.1
        arrow_x = x_min + (x_max - x_min) * arrow_scale
        arrow_y = y_min + (y_max - y_min) * arrow_scale
        
        ax.annotate('', xy=(arrow_x, y_min), xytext=(x_min, y_min), arrowprops=dict(facecolor='black', width=1.5, headwidth=8, headlength=10))
        ax.annotate('', xy=(x_min, arrow_y), xytext=(x_min, y_min), arrowprops=dict(facecolor='black', width=1.5, headwidth=8, headlength=10))
        
        ax.text(arrow_x + (x_max - x_min) * 0.06, y_min, 'UMAP1', fontsize=20, ha='center', va='center')
        ax.text(x_min, arrow_y + (y_max - y_min) * 0.06, 'UMAP2', fontsize=20, ha='center', va='center', rotation=90)
        
        for artist in ax.collections:
            artist.set_rasterized(True)
        
        plt.savefig(f"{filepath}.png", bbox_inches="tight")
        plt.savefig(f"{filepath}.svg", bbox_inches="tight")
        plt.savefig(f"{filepath}.pdf", bbox_inches="tight")
        plt.show()


#Personalized UMAP plot for expression of genes
def custom_umap_for_genes(adata, color, title, filepath, size = 4, legend_fontsize = 10, legend_loc = "right margin", bbox_to_anchor_x = 1):
    with plt.rc_context({'figure.figsize': (17, 15)}):
        ax = sc.pl.umap(adata,color=color,size=size, frameon=False, legend_fontsize=legend_fontsize, title=title, show=False, colorbar_loc=None)
        
        im = ax.collections[0]
    
        cbar = plt.colorbar(im, ax=ax, shrink=0.2, pad=0.02)
        cbar.ax.tick_params(labelsize=15)
        
        handles, labels = ax.get_legend_handles_labels()
        
        ax.legend(handles, labels, scatterpoints=1, fontsize=10, markerscale=2, bbox_to_anchor=(1, 0.5), bbox_transform=ax.transAxes, frameon=False)
        
        x_min, x_max = ax.get_xlim()
        y_min, y_max = ax.get_ylim()
        
        arrow_scale = 0.1    
        arrow_x = x_min + (x_max - x_min) * arrow_scale
        arrow_y = y_min + (y_max - y_min) * arrow_scale
    
        ax.annotate('', xy=(arrow_x, y_min), xytext=(x_min, y_min), arrowprops=dict(facecolor='black', width=1.5, headwidth=8, headlength=10))
        ax.annotate('', xy=(x_min, arrow_y), xytext=(x_min, y_min), arrowprops=dict(facecolor='black', width=1.5, headwidth=8, headlength=10))
        
        ax.text(arrow_x + (x_max - x_min) * 0.06, y_min, 'UMAP1', fontsize=20, ha='center', va='center')
        ax.text(x_min, arrow_y + (y_max - y_min) * 0.06, 'UMAP2', fontsize=20, ha='center', va='center', rotation=90)
        
        for artist in ax.collections:
            artist.set_rasterized(True)

        plt.savefig(f"{filepath}.png", bbox_inches="tight")
        plt.savefig(f"{filepath}.svg", bbox_inches="tight")
        plt.savefig(f"{filepath}.pdf", bbox_inches="tight")
        plt.show()


def plot_cell_proportions(df_to_plot, filepath, color_list):
    with plt.rc_context({'figure.figsize': (10, 6)}):
        fig, ax = plt.subplots()
        
        df_to_plot.plot(kind='bar',stacked=True, width=0.8, color=color_list, ax=ax)
        
        handles, labels = ax.get_legend_handles_labels()
        
        ax.legend(handles[::-1], labels[::-1], bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0.)
        
        ax.set_ylabel('Cell Fraction')
        ax.set_title('Cell type proportions per sex and stage')
        
        ax.set_xticklabels([])
        ax.set_xlabel('Developmental stage')
        
        ax.annotate('', xy=(0, -0.05), xytext=(6, -0.05), xycoords=ax.get_xaxis_transform(), textcoords=ax.get_xaxis_transform(), 
                arrowprops=dict(arrowstyle='<-', lw=2, color='black'))
        
        ax.text((0 + 6) / 2, -0.05, 'female', ha='center', va='center', transform=ax.get_xaxis_transform())
        
        ax.annotate('', xy=(11, -0.05), xytext=(7, -0.05), xycoords=ax.get_xaxis_transform(), textcoords=ax.get_xaxis_transform(), 
                arrowprops=dict(arrowstyle='->', lw=2, color='black'))
        
        ax.text((7 + 11) / 2, -0.05, 'male', ha='center', va='center', transform=ax.get_xaxis_transform())
        
        plt.tight_layout()
        
        plt.savefig(f"figures/{filepath}.svg", format="svg", dpi=300, bbox_inches="tight")
        plt.savefig(f"figures/{filepath}.png", format="png", dpi=300, bbox_inches="tight")
        plt.savefig(f"figures/{filepath}.pdf", format="pdf", dpi=300, bbox_inches="tight")
        plt.show()



#Get a barplot with the proportion of a particular cell type with respect to the somatic gonad
def proportion_barplots(adata_female, adata_male, cell_types_to_keep):
    phase_order = ['G1','G2M','S']
    color_map = {'G1':'#1f77b4','G2M':'#ff7f0e','S':'#2ca02c'}

    af = adata_female[adata_female.obs['annotation_somatic_gonad_female_1.5'].isin(cell_types_to_keep)].copy()
    am = adata_male[adata_male.obs['annotation_somatic_gonad_male_1.3_with_subs'].isin(cell_types_to_keep)].copy()

    gf = af.obs.groupby(['sample_name','phase']).size().unstack(fill_value=0)
    gm = am.obs.groupby(['sample_name','phase']).size().unstack(fill_value=0)

    for df in (gf, gm):
        for p in phase_order:
            if p not in df.columns:
                df[p] = 0
        df[:] = df[phase_order].astype(int)

    totals_f = adata_female.obs['sample_name'].value_counts().sort_index()
    totals_m = adata_male.obs['sample_name'].value_counts().sort_index()

    def order_by_stage_numeric(df):
        df2 = df.reset_index()
        cn = df2.columns[0]
        df2['stage_num'] = pd.to_numeric(df2[cn].astype(str).str.extract(r'(\d+)', expand=False), errors='coerce').fillna(-1).astype(int)
        df2 = df2.sort_values('stage_num').set_index(cn)
        return df2[df.columns]
    gf = order_by_stage_numeric(gf)
    gm = order_by_stage_numeric(gm)

    def normalize_pct(counts_df, totals_series):
        t = totals_series.reindex(counts_df.index).replace(0, np.nan)
        return counts_df.div(t, axis=0).fillna(0) * 100.0
    gf_pct = normalize_pct(gf, totals_f)
    gm_pct = normalize_pct(gm, totals_m)

    def make_fig(df, title, ylabel):
        x = np.arange(len(df))
        bottom = np.zeros(len(df))
        fig, ax = plt.subplots(figsize=(max(6, 0.35*len(df)), 5))
        for p in phase_order:
            vals = df[p].values
            ax.bar(x, vals, bottom=bottom, label=p, color=color_map[p], width=0.8)
            bottom = bottom + vals
        ax.set_xticks(x)
        ax.set_xticklabels(df.index, rotation=45, ha='right')
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.legend(title='phase', bbox_to_anchor=(1.02,1), loc='upper left')
        plt.tight_layout()
        return fig

    fig_f_abs = make_fig(gf, 'ABSOLUTE SLC (Female)', 'Total cell number')
    fig_m_abs = make_fig(gm, 'ABSOLUTE SLC (Male)', 'Total cell number')
    fig_f_pct = make_fig(gf_pct, 'Normalized % of SLCs per sample (Female)', '% of SLCs per sample')
    fig_m_pct = make_fig(gm_pct, 'Normalized % of SLCs per sample (Male)', '% of SLCs per sample')

    return {'female_abs': fig_f_abs, 'male_abs': fig_m_abs, 'female_pct': fig_f_pct, 'male_pct': fig_m_pct}



#Lineplot showing the tendency of SLC in the somatic gonad through stages
def proportion_lineplot(adata_female, adata_male, cell_types_to_keep, ylab, phase_order=['G1','G2M','S'],
                        save_path=None):
    color_f = '#CC6666'
    color_m = '#3366CC'

    af = adata_female[adata_female.obs['annotation_somatic_gonad_female_1.5'].isin(cell_types_to_keep)].copy()
    am = adata_male[adata_male.obs['annotation_somatic_gonad_male_1.3_with_subs'].isin(cell_types_to_keep)].copy()

    #Total number of cells
    totals_female_all = adata_female.obs['sample_name'].value_counts().sort_index()
    totals_male_all   = adata_male.obs['sample_name'].value_counts().sort_index()

    gf = af.obs.groupby(['sample_name','phase']).size().unstack(fill_value=0)
    gm = am.obs.groupby(['sample_name','phase']).size().unstack(fill_value=0)

    for df in (gf, gm):
        for p in phase_order:
            if p not in df.columns:
                df[p] = 0
    gf = gf[phase_order].fillna(0).astype(int)
    gm = gm[phase_order].fillna(0).astype(int)

    #Normalize per sample
    def normalize_by_original_totals(counts_df, totals_series):
        totals_for_df = totals_series.reindex(counts_df.index)
        totals_for_df = totals_for_df.replace(0, np.nan)
        norm = counts_df.div(totals_for_df, axis=0).fillna(0)
        return norm

    gf_norm = normalize_by_original_totals(gf, totals_female_all)
    gm_norm = normalize_by_original_totals(gm, totals_male_all)

    gf_pct = gf_norm * 100.0
    gm_pct = gm_norm * 100.0

    pct_f = gf_pct.sum(axis=1)
    pct_m = gm_pct.sum(axis=1)

    def get_stage(s):
        m = re.search(r'(\d+)', str(s))
        return int(m.group(1)) if m else None
        
    df_f = pd.DataFrame({'stage': [get_stage(s) for s in pct_f.index], 'pct': pct_f.values}).dropna()
    df_m = pd.DataFrame({'stage': [get_stage(s) for s in pct_m.index], 'pct': pct_m.values}).dropna()

    df_f_mean = df_f.groupby('stage')['pct'].mean().sort_index()
    df_m_mean = df_m.groupby('stage')['pct'].mean().sort_index()

    df = pd.concat([df_f_mean, df_m_mean], axis=1).sort_index()
    df.columns = ['female', 'male']

    x = df.index.values.astype(int)

    #Plot
    fig, ax = plt.subplots(figsize=(max(8, 0.5*len(x)), 5))
    ax.plot(x, df['female'].values, marker='o', color= color_f, label='Female', alpha=0.9)
    ax.plot(x, df['male'].values,   marker='o',color = color_m, label='Male',   alpha=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels([str(int(i)) for i in x], rotation=45, ha='right')
    ax.set_xlabel('Stages (dpc)')
    ax.set_ylabel(ylab)
    ax.legend()
    plt.tight_layout()

    #Save
    if save_path:
        fig.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.close(fig)




def plot_CYP17A1_by_stage_sex(adata,
                              gene='CYP17A1',
                              sample_col='sample_name',
                              annot_col='annotation_for_lineplot',
                              save_path=None):

    #Helpers
    get_sex = lambda s: (re.search(r'(female|male)', str(s), re.I).group(1).lower()
                         if re.search(r'(female|male)', str(s), re.I) else None)
    get_stage_from_index = lambda idx: idx.str.extract(r'(\d+)')[0]

    ann = adata.obs[annot_col].astype(str)
    mask_support = ann.str.contains('supporting-like', case=False, na=False)
    mask_leydig  = ann.str.contains('leydig', case=False, na=False)

    sexes = adata.obs[sample_col].astype(str).apply(get_sex)

    def mean_expr_by_stage(mask):
        sub = adata[mask]
        if sub.shape[0] == 0:
            return pd.Series(dtype=float)
        X = sub[:, gene].X
        vals = X.toarray().ravel() if hasattr(X, "toarray") else np.asarray(X).ravel()
        samples = sub.obs[sample_col].astype(str).values
        s = pd.Series(vals, index=samples).groupby(level=0).mean()  # media por sample
        stages = get_stage_from_index(s.index.to_series())
        df = pd.DataFrame({'expr': s})
        df['stage'] = stages
        df = df.dropna(subset=['stage'])
        if df.empty:
            return pd.Series(dtype=float)
        df['stage'] = df['stage'].astype(int)
        return df.groupby('stage')['expr'].mean().sort_index()

    s_support_f = mean_expr_by_stage(mask_support & (sexes == 'female'))
    s_support_m = mean_expr_by_stage(mask_support & (sexes == 'male'))
    s_fetal_m    = mean_expr_by_stage(mask_leydig  & (sexes == 'male'))

    series_by_type = {
        'Supporting-like female': s_support_f,
        'Supporting-like male':   s_support_m,
        'Fetal Leydig':           s_fetal_m
    }

    df_all = pd.concat(series_by_type, axis=1).fillna(0)
    if df_all.shape[0] == 0:
        raise RuntimeError("No data was found.")
    df_all = df_all.sort_index()

    colors = {'Supporting-like female':'#E68080', 'Supporting-like male':'#3366CC', 'Fetal Leydig':'#C86A3F'}
    x = df_all.index.values.astype(int)

    fig, ax = plt.subplots(figsize=(max(8, 0.5*len(x)), 5))
    for name in ['Supporting-like female', 'Supporting-like male', 'Fetal Leydig']:
        if name in df_all.columns:
            ax.plot(x, df_all[name].values, marker='o', label=name, color=colors.get(name))
    ax.set_xticks(x)
    ax.set_xlabel('Stages (dpc)')
    ax.set_ylabel(f'Mean {gene} expression')
    ax.legend()
    plt.tight_layout()

    if save_path:
        fig.savefig(save_path, bbox_inches='tight')
        plt.close(fig)
    else:
        plt.show()




#Aggregated score
def plot_score_genes_by_stage_sex(adata,
                                  genes=['CYP17A1','CYP11A1','STAR'],
                                  score_name='score_steroidogenesis',
                                  sample_col='sample_name',
                                  annot_col='annotation_for_lineplot',
                                  save_path=None):
    #Aggreggated score
    sc.tl.score_genes(adata, gene_list=genes, score_name=score_name, use_raw=False)

    def get_sex(s):
        m = re.search(r'(female|male)', str(s), re.I)
        return m.group(1).lower() if m else None

    def get_stage(s):
        m = re.search(r'(\d+)', str(s))
        return int(m.group(1)) if m else None

    annots = adata.obs[annot_col].astype(str)
    mask_support = annots.str.contains('support', case=False, na=False)
    mask_fetal_leydig = annots.str.contains('leydig', case=False, na=False)
    sexes = adata.obs[sample_col].astype(str).apply(get_sex)

    def mean_score_by_stage(mask, restrict_sex=None):
        idx = adata.obs_names[mask & (sexes == restrict_sex) if restrict_sex else mask]
        samples = adata.obs.loc[idx, sample_col].astype(str)
        scores = adata.obs.loc[idx, score_name]
        df = pd.DataFrame({'sample': samples.values, 'score': scores.values})
        df['stage'] = df['sample'].apply(get_stage)
        return df.dropna(subset=['stage']).groupby('stage')['score'].mean().sort_index()

    s_support_f = mean_score_by_stage(mask_support, 'female')
    s_support_m = mean_score_by_stage(mask_support, 'male')
    s_fetal_m = mean_score_by_stage(mask_fetal_leydig, 'male')

    series_by_type = {
        'Supporting-like female': s_support_f,
        'Supporting-like male':   s_support_m,
        'Fetal Leydig male':      s_fetal_m
    }

    df_all = pd.concat(series_by_type, axis=1).fillna(0).sort_index()
    x = df_all.index.values.astype(int)

    colors = {'Supporting-like female':'#CC6666', 'Supporting-like male':'#3366CC', 'Fetal Leydig male':'#33AA66'}
    fig, ax = plt.subplots(figsize=(max(8, 0.5*len(x)), 5))
    for ct in ['Supporting-like female','Supporting-like male','Fetal Leydig male']:
        if ct in df_all.columns:
            ax.plot(x, df_all[ct].values, marker='o', color=colors[ct], label=ct, alpha=0.9)

    ax.set_xticks(x)
    ax.set_xticklabels([str(int(i)) for i in x], rotation=45, ha='right')
    ax.set_xlabel('Stages (dpc)')
    ax.set_ylabel(f'Score: {" + ".join(genes)}')
    ax.legend()
    plt.tight_layout()

    if save_path:
        fig.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.close(fig)
    else:
        plt.show()

