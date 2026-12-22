/* For simple graph6 records of orders 2..13.  gcc -O3 -std=c99 allcuts.c
   Example: See README.md for commands.
   Read simple graphs, with no external library. */
#include <stdint.h>
#include <stdio.h>
#include <inttypes.h>
#include <string.h>
#include <stdlib.h>
#define N 13
static int index1[1<<N], weight[1<<N], cut[1<<N];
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

static int maxdeg[1<<N],deg[N];
static int verify(void) {
    int top=0,A=0,B=0;
    for(int i=0;i<n;i++){
        deg[i]=weight[adj[i]];
        if(deg[i]<2)return 0;
        if(deg[i]>top)top=deg[i];
    }
    for(int i=0;i<n;i++){
        if(deg[i]==top)A|=1<<i;
        if(deg[i]==top-1)B|=1<<i;
    }
    for(int s=1;s<=full;s++){
        int t=s&(s-1), i=index1[s-t];
        cut[s]=cut[t]+deg[i]-2*weight[adj[i]&t];
        maxdeg[s]=maxdeg[t]>deg[i]?maxdeg[t]:deg[i];
    }
    for(int s=1;s<=full/2;s++){
        int t=full-s;
        if(cut[s]<maxdeg[s] && cut[s]<maxdeg[t])return 0;
        if(weight[B]>=2 && cut[s]<top &&
          ((!(A&s)&&!(B&t))||(!(A&t)&&!(B&s))))return 0;
    }
    return 1;
}
int main(void){
    char line[1024];
    uint64_t count=0,checks=0;
    for(int i=0;i<N;i++)index1[1<<i]=i;
    for(int i=1;i<(1<<N);i++)weight[i]=1+weight[i&(i-1)];
    while(fgets(line,sizeof line,stdin)){
        line[strcspn(line,"\r\n")]=0;
        if(!*line)continue;
        if(!parse(line)||!verify()){
            fprintf(stderr,"bad input or failed: %s\n",line);return 2;
        }
        count++;checks+=full/2;
    }
    printf("verified graphs=%" PRIu64 "  cuts=%" PRIu64 "\n",count,checks);
    return 0;
}
