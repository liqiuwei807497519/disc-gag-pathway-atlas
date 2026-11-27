"""Dispatch the figure-specific atlas encodings, retaining stable panel identifiers."""
def finish(page):
    if page.n=='S9':
        from path_supplement_figure import draw
        draw(page);return
    if page.n=='S8':
        from turnover_supplement import draw
        draw(page);return
    if page.n==1:
        from country_atlas import geographic_register
        geographic_register(page)
        from concentration_atlas import draw
        draw(page)
    elif page.n==2:
        from country_atlas import national
        national(page)
    elif page.n==3:
        from variant_atlas import genomic
        genomic(page)
    elif page.n==5:
        from tissue_atlas import spatial_field
        spatial_field(page)
    elif page.n==6:
        from product_atlas import tissue
        tissue(page)
    elif page.n==7:
        from product_atlas import engineered
        engineered(page)
    elif page.n==8:
        from variant_atlas import proteins
        proteins(page)
    elif page.n==9:
        from tissue_atlas import partners
        partners(page)
    elif isinstance(page.n,str):
        from supporting_atlas import supporting
        supporting(page)

    if isinstance(page.n,int):
        from expanded_main import run
        run(page)
    else:
        import extra_rna_proteome,extra_biochemistry,extra_regulation
        addition={'S1':extra_rna_proteome.s1,'S2':extra_rna_proteome.s2,'S3':extra_biochemistry.s3,'S4':extra_biochemistry.s4,'S5':extra_rna_proteome.s5,'S6':extra_regulation.s6,'S7':extra_regulation.s7}
        addition[page.n](page)
    from expansion_spacing import finish as fit_small_panels
    fit_small_panels(page)

    if page.n in (3,4):
        from human_plates import genetic,cell_disc
        (genetic if page.n==3 else cell_disc)(page)
    elif page.n in (5,6):
        from matrix_plates import spatial_disc,glycan
        (spatial_disc if page.n==5 else glycan)(page)
    elif page.n in (7,8,9):
        from interaction_plates import engineered,loading,ecology
        {7:engineered,8:loading,9:ecology}[page.n](page)
    elif isinstance(page.n,str):
        from supporting_forms import draw
        draw(page)

    if page.n in (3,6,7):
        from story_figures import clinical,disc,engineered
        {3:clinical,6:disc,7:engineered}[page.n](page)
    if page.n==8:
        from pressure_story import draw as pressure_endpoints
        pressure_endpoints(page)

    if page.n==6:
        from final_assay_details import four_sulphate
        four_sulphate(page)
    elif page.n==8:
        from final_assay_details import leading_edge
        leading_edge(page)

    from age_figures import age_profiles,genetics as ancestry_panel,donor,turnover
    if page.n in (1,2):age_profiles(page)
    if page.n==3:ancestry_panel(page)
    if page.n==4:donor(page)
    if page.n==9:turnover(page)

    if page.n in (3,4,9):
        from path_plates import main_genetics,cell_landscape,turnover_link
        {3:main_genetics,4:cell_landscape,9:turnover_link}[page.n](page)
