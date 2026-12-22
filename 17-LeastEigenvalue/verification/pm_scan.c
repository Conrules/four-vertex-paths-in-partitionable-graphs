/* Compute local vertex connectivities by the separator definition.
 * Usage: pm_scan n input.g6 output.bin
 * Record = graph6 row (without newline), n bytes of degrees, n*n bytes of P.
 * Graph6 with 2<=n<=16, no file header. No calls to graph libraries.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define LIM 16
static int local[LIM],nb[1<<LIM],pc[1<<LIM],idx[1<<LIM];
static unsigned char p[LIM*LIM],d[LIM];
int main(int argc,char **argv){
 if(argc!=4)return 2;
 int n=atoi(argv[1]);
 if(n<2||n>LIM)return 3;
 FILE *f=fopen(argv[2],"rb"), *o=fopen(argv[3],"wb");
 if(!f||!o)return 4;
 char line[128]; long long count=0;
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
  if(fwrite(line,1,gsize,o)!=(size_t)gsize||fwrite(d,1,n,o)!=(size_t)n||
     fwrite(p,1,n*n,o)!=(size_t)n*n)return 6;
  count++;
 }
 if(ferror(f)||fclose(o))return 7;
 fclose(f);printf("%d graphs at n=%d\n",(int)count,n);
 return 0;
}
