int *find_split_regions(float *, int, int);
void calculate_split_offset(int *,float *,
			    float *,float *,float *,float *,int, int);
struct point *copy_cell_for_split_regions(struct point *,int);
extern float fret_mx,fret_my,fret_bx,fret_by;
