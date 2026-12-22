/* Compute local vertex connectivities by the separator definition.
 * Usage: pm_exact n input.g6 exceptions.bin
 * Save only if lambda_min < -(n-1). Record = graph6 row (without newline), n bytes of degrees, n*n bytes of P.
 * Graph6 with 2<=n<=10, no file header. No calls to graph libraries.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define LIM 10
static int local[LIM],nb[1<<LIM],pc[1<<LIM],idx[1<<LIM];
static unsigned char p[LIM*LIM],d[LIM];
/* Fraction-free symmetric elimination of P+(n-1)I.
   Every stored entry is a minor of order <=10 with absolute value
   <= (9 sqrt(10))^10 < 30^10 by Hadamard. Intermediate products
   use at most 2*30^20 < 2^101. Skipped null rows cost no pivot. */
typedef long long INT;
static int test(int n){
 INT t[LIM][LIM],prev=1;
 for(int i=0;i<n;i++)for(int j=i;j<n;j++) t[i][j]=(i==j?n-1:p[i*n+j]);
 int singular=0;
 for(int k=0;k<n;k++){
  INT c=t[k][k];
  if(c<0)return -1;
  if(c==0){
   for(int j=k+1;j<n;j++)if(t[k][j]!=0)return -1;
   singular=1;continue;
  }
  for(int i=k+1;i<n;i++)for(int j=i;j<n;j++){
   if(k<6)t[i][j]=(c*t[i][j]-t[k][i]*t[k][j])/prev;
   else t[i][j]=(INT)(((__int128)c*t[i][j]-(__int128)t[k][i]*t[k][j])/prev);
  }
  prev=c;
 }
 return singular?0:1;
}
int main(int argc,char **argv){
 if(argc!=4)return 2;
 int n=atoi(argv[1]);
 if(n<2||n>LIM)return 3;
 FILE *f=fopen(argv[2],"rb"), *o=fopen(argv[3],"wb");
 if(!f||!o)return 4;
 char line[128]; long long count=0,zero=0,neg=0;
 const int all=(1<<n)-1, gsize=1+(n*(n-1)/2+5)/6;
 for(int i=0;i<n;i++)idx[1<<i]=i;
 for(int a=1;a<=all;a++)pc[a]=1+pc[a&(a-1)];
 while(fgets(line,sizeof(line),f)){
  if(line[0]!=63+n || strcspn(line,"\r\n")!=(size_t)gsize)return 5;
  memset(local,0,sizeof(local));
  for(int j=1,k=0;j<n;j++)for(int i=0;i<j;i++,k++)
   if(((line[1+k/6]-63)>>(5-k%6))&1){local[i]|=1<<j;local[j]|=1<<i;}
  nb[0]=0;
  for(int a=1;a<=all;a++)nb[a]=nb[a&(a-1)]|local[idx[a&-a]];
  for(int i=0;i<n;i++){
   d[i]=pc[local[i]];p[i*n+i]=0;
   for(int j=0;j<i;j++){
    /* In G-ij choose the retained side containing i. It avoids j
       and all j-neighbours except possibly i. Pay for its boundary. */
    int mask=all&~(local[j]|(1<<j)|(1<<i)),i1=1<<i,j1=1<<j;
    int best=pc[local[i]],direct=!!(local[i]&j1);
    for(int b=mask;;b=(b-1)&mask){
     int a=b|i1,cut=pc[nb[a]&~(a|j1)]+direct;
     if(cut<best)best=cut;
     if(!b||best==direct)break;
    }
    p[i*n+j]=p[j*n+i]=(unsigned char)best;
   }
  }
  int r=test(n);count++;
  if(r>=0){zero+=!r;continue;}
  neg++;
  if(fwrite(line,1,gsize,o)!=(size_t)gsize||fwrite(d,1,n,o)!=(size_t)n||
     fwrite(p,1,n*n,o)!=(size_t)n*n)return 6;
 }
 if(ferror(f)||fclose(o))return 7;
 fclose(f);printf("n=%d total=%d singular_PSD=%d not_PSD=%d\n",n,(int)count,(int)zero,(int)neg);
 return 0;
}
