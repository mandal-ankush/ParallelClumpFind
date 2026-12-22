#include "ClumpFind.h"

/* ---------------------------------------------------------------------------
   Merge raw clumps that are not separated by a deep enough valley.

   Every process lists the parts of raw clumps and of contacts between them
   that it can see. The lists are combined on all processes, so the decision
   to merge always uses the complete clumps.
   ------------------------------------------------------------------------ */

#define LIST_START  4096

static int CompareClumps(const void *x, const void *y)
{
  const Clump *p = x, *q = y;
  return (p->label > q->label) - (p->label < q->label);
}

static int CompareContacts(const void *x, const void *y)
{
  const Contact *p = x, *q = y;
  if (p->a != q->a) return (p->a > q->a) - (p->a < q->a);
  return (p->b > q->b) - (p->b < q->b);
}

/* Final order: densest peak first */
static int ComparePeaks(const void *x, const void *y)
{
  const Clump *p = x, *q = y;
  if (p->peak != q->peak) return (p->peak < q->peak) - (p->peak > q->peak);
  return CompareClumps(x, y);
}

/* Sort a list and combine the entries of the same clump */
static int64_t ReduceClumps(Clump *c, int64_t n)
{
  int64_t i, m = 0;
  if (n == 0) return 0;
  qsort(c, n, sizeof(Clump), CompareClumps);
  for (i=1; i<n; i++){
    if (c[i].label == c[m].label){
      c[m].ncell += c[i].ncell;
      c[m].peak   = MAX(c[m].peak, c[i].peak);
    }else{
      c[++m] = c[i];
    }
  }
  return m+1;
}

static int64_t ReduceContacts(Contact *c, int64_t n)
{
  int64_t i, m = 0;
  if (n == 0) return 0;
  qsort(c, n, sizeof(Contact), CompareContacts);
  for (i=1; i<n; i++){
    if (c[i].a == c[m].a && c[i].b == c[m].b){
      c[m].ncontact += c[i].ncontact;
      c[m].saddle    = MAX(c[m].saddle, c[i].saddle);
    }else{
      c[++m] = c[i];
    }
  }
  return m+1;
}

static Clump *ListClumps(int64_t ***label, double ***rho, int64_t *nclump)
{
  int i, j, k;
  int64_t n = 0, nmax = LIST_START;
  Clump *list = SafeMalloc(nmax*sizeof(Clump));

  DOM_LOOP(k,j,i){
    int64_t this = label[k][j][i];
    if (this < 0) continue;

    if (n > 0 && list[n-1].label == this){
      list[n-1].ncell++;
      list[n-1].peak = MAX(list[n-1].peak, rho[k][j][i]);
      continue;
    }
    if (n == nmax){
      n = ReduceClumps(list, n);
      if (n > nmax/2) list = SafeRealloc(list, (nmax *= 2)*sizeof(Clump));
    }
    list[n++] = (Clump){.label = this, .ncell = 1, .peak = rho[k][j][i]};
  }
  n = ReduceClumps(list, n);

  Clump *all = GatherAll(list, n, sizeof(Clump), nclump);
  *nclump = ReduceClumps(all, *nclump);
  free(list);
  return all;
}

static Contact *ListContacts(int64_t ***label, double ***rho, int64_t *ncontact)
{
  int i, j, k, i1, j1, k1;
  int64_t n = 0, nmax = LIST_START;
  Contact *list = SafeMalloc(nmax*sizeof(Contact));

  DOM_LOOP(k,j,i){
    int64_t a = label[k][j][i];
    if (a < 0) continue;

    for (k1=-1; k1<=1; k1++){
      for (j1=-1; j1<=1; j1++){
        for (i1=-1; i1<=1; i1++){
          int64_t b = label[k+k1][j+j1][i+i1];
          if (b <= a) continue;   /* background, same clump, or counted from b */

          double saddle = MAX(rho[k][j][i], rho[k+k1][j+j1][i+i1]);
          if (n > 0 && list[n-1].a == a && list[n-1].b == b){
            list[n-1].ncontact++;
            list[n-1].saddle = MAX(list[n-1].saddle, saddle);
            continue;
          }
          if (n == nmax){
            n = ReduceContacts(list, n);
            if (n > nmax/2) list = SafeRealloc(list, (nmax *= 2)*sizeof(Contact));
          }
          list[n++] = (Contact){.a = a, .b = b, .ncontact = 1, .saddle = saddle};
        }
      }
    }
  }
  n = ReduceContacts(list, n);

  Contact *all = GatherAll(list, n, sizeof(Contact), ncontact);
  *ncontact = ReduceContacts(all, *ncontact);
  free(list);
  return all;
}

static int64_t FindClump(const Clump *clumps, int64_t n, int64_t label)
{
  Clump key = {.label = label};
  const Clump *hit = bsearch(&key, clumps, n, sizeof(Clump), CompareClumps);
  if (hit == NULL) Fatal("internal error: unknown clump label");
  return hit - clumps;
}

/* Is the valley between two clumps too shallow to separate them? */
static int ShouldMerge(double peak1, double peak2, double saddle, double saddle_th)
{
  double low   = MIN(peak1, peak2);
  double ratio = low/MAX(peak1, peak2);

  if (saddle > saddle_th) return YES;
  if (ratio < MERGE_LOW_RATIO  && saddle > MERGE_LOW_SADDLE*low)  return YES;
  if (ratio > MERGE_HIGH_RATIO && saddle > MERGE_HIGH_SADDLE*low) return YES;
  return NO;
}

/* Union-find: representative of the group that contains x */
static int64_t FindGroup(int64_t *parent, int64_t x)
{
  while (parent[x] != x){
    parent[x] = parent[parent[x]];
    x = parent[x];
  }
  return x;
}

/* Write the final clump number of each cell to id (1 = densest peak,
   BACKGROUND = no clump) and return the number of clumps */
int MergeClumps(int64_t ***label, double ***rho, cmdLine *cmd, int ***id)
{
  int i, j, k;
  int64_t n, nclump, ncontact, nfinal = 0;

  Clump   *clumps   = ListClumps(label, rho, &nclump);
  Contact *contacts = ListContacts(label, rho, &ncontact);

  /* -- group the clumps -- */

  int64_t *parent = SafeMalloc(nclump*sizeof(int64_t));
  for (n=0; n<nclump; n++) parent[n] = n;

  for (n=0; n<ncontact; n++){
    if (contacts[n].ncontact < MIN_CONTACTS) continue;
    int64_t a = FindClump(clumps, nclump, contacts[n].a);
    int64_t b = FindClump(clumps, nclump, contacts[n].b);
    if (ShouldMerge(clumps[a].peak, clumps[b].peak, contacts[n].saddle, cmd->saddle_th)){
      a = FindGroup(parent, a);
      b = FindGroup(parent, b);
      if (a != b) parent[MAX(a,b)] = MIN(a,b);
    }
  }
  free(contacts);

  /* -- add up each group, drop small ones and number the rest -- */

  Clump *groups = SafeMalloc(nclump*sizeof(Clump));
  for (n=0; n<nclump; n++) groups[n] = (Clump){.label = n, .ncell = 0, .peak = -HUGE_VAL};
  for (n=0; n<nclump; n++){
    Clump *g = &groups[FindGroup(parent, n)];
    g->ncell += clumps[n].ncell;
    g->peak   = MAX(g->peak, clumps[n].peak);
  }
  for (n=0; n<nclump; n++){
    if (parent[n] == n && groups[n].ncell >= cmd->min_cell) groups[nfinal++] = groups[n];
  }
  qsort(groups, nfinal, sizeof(Clump), ComparePeaks);

  int *number = SafeMalloc(nclump*sizeof(int));
  for (n=0; n<nclump; n++) number[n] = BACKGROUND;
  for (n=0; n<nfinal; n++) number[groups[n].label] = (int) n + 1;

  /* -- number the cells -- */

  int64_t last = BACKGROUND;
  int last_id  = BACKGROUND;
  DOM_LOOP(k,j,i){
    int64_t this = label[k][j][i];
    if (this != last){
      last    = this;
      last_id = BACKGROUND;
      if (this >= 0) last_id = number[FindGroup(parent, FindClump(clumps, nclump, this))];
    }
    id[k][j][i] = last_id;
  }

  free(number);
  free(groups);
  free(parent);
  free(clumps);
  return (int) nfinal;
}
