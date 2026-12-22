/* For simple graph6 records of orders 2..13.  gcc -O3 -std=c99 allcuts.c
   Example: See README.md for commands.
   Read simple graphs, with no external library. */
#include <stdint.h>
#include <stdio.h>
#include <inttypes.h>
#include <string.h>
#include <stdlib.h>
#define N 13
static int index1[1<<N], weight[1<<N], cut[1<<N], linkto[1<<N];
static int n,adj[N],full;
static int parse(const char *s){
    n=(unsigned char)s[0]-63;
    if(n<2||n>N||strlen(s)!=(size_t)(1+(n*(n-1)/2+5)/6))return 0;
    full=(1<<n)-1;
    memset(adj,0,sizeof adj);
    int p=0;
    for(int j=1;j<n;j++)for(int i=0;i<j;i++,p++){
        int x=(unsigned char)s[1+p/6]-63;
        if(x<0||x>=64)return 0;
        if(x&(32>>(p%6))){adj[i]|=1<<j;adj[j]|=1<<i;}
    }
    return 1;
}
static unsigned sequence_code(void){
    int head[N]={0},deg[N],parts[N],b=1,dmax=0,w[N]={0};
    for(int i=0;i<n;i++){
        deg[i]=weight[adj[i]];
        if(deg[i]>dmax)dmax=deg[i];
    }
    for(int s=1;s<(1<<(n-1));s++){
        int z=s&(s-1),i=index1[s-z];
        int c=cut[z]+deg[i]-2*weight[adj[i]&z];
        cut[s]=c;
        if(c==0)return 0;
        if(c<dmax){linkto[s]=head[c];head[c]=s;}
    }
    parts[0]=full;
    for(int c=1;c<dmax;c++)for(int s=head[c];s;s=linkto[s]){
        int old=b;
        for(int j=0;j<old;j++){
            int t=parts[j]&s;
            if(t && t!=parts[j]){
                w[n-b]=c;
                parts[b++]=t;
                parts[j]^=t;
            }
        }
    }
    for(int i=1;i<=n-b;i++)w[i]=dmax;
    /* Sequence in stars and bars coding, with strictly increasing positions. */
    unsigned code=0;
    for(int i=1;i<n;i++)code|=1u<<(w[n-i]+i-2);
    return code;
}
static unsigned char seen[1<<(2*N-3)];
int main(void){
    char line[1024];
    uint64_t count=0,distinct=0;
    int order=0;
    for(int i=0;i<N;i++)index1[1<<i]=i;
    for(int i=1;i<(1<<N);i++)weight[i]=1+weight[i&(i-1)];
    while(fgets(line,sizeof line,stdin)){
        line[strcspn(line,"\r\n")]=0;
        if(!*line)continue;
        if(!parse(line)||(order&&n!=order)){fputs("invalid input or mixed order\n",stderr);return 2;}
        order=n;count++;
        unsigned c=sequence_code();
        if(!c){fputs("disconnected input\n",stderr);return 3;}
        if(!seen[c]){
            seen[c]=1;distinct++;
            int j=0;
            for(int i=0;i<2*n-3;i++)if(c&(1u<<i)){
                printf("%d%c",1+i-j,j==n-2?'\n':' ');
                j++;
            }
        }
    }
    fprintf(stderr,"graphs=%" PRIu64 "  cut lists=%" PRIu64 "\n",count,distinct);
    return 0;
}
