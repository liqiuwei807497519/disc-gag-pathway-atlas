"""Run from the delivered folder: python Code/redraw.py 1 2 ... 9"""
from pathlib import Path
import sys
import studio
def run(n):
    if n<3:
        from burden import run as gbd
        studio.style();gbd(n);return
    import human,chemistry,matrix,genetics,cells,spatial,tissue_chem,function,loading,signature
    studio.style();page=studio.Studio(n);studio.CURRENT=page
    drawers={3:(genetics.draw,human.genetics),4:(cells.draw,human.cells),5:(spatial.draw,human.spatial),
             6:(tissue_chem.draw,chemistry.tissue),7:(function.draw,chemistry.enzyme),
             8:(loading.draw,matrix.pressure),9:(signature.partner_map,matrix.ecology)}
    main,extra=drawers[n];main(page);extra()
    import details,details_matrix,details_load
    polish={3:details.genetics,4:details.cells,5:details_matrix.spatial,6:details_matrix.chemistry,7:details_matrix.function,8:details_load.loading,9:details_load.ecology}
    from labels import apply
    polish[n](page);apply(page)
    from molecular_focus import apply as arrange_focus
    arrange_focus(page);page.export()
if __name__=='__main__':
    for index in (list(map(int,sys.argv[1:])) or list(range(1,10))):
        run(index);print(f'Figure {index}',flush=True)

