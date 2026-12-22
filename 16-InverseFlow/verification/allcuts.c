/* For simple graph6 records of orders 3..11.  gcc -O3 -std=c99 allcuts.c
   Example: geng -q -C 9 | ./a.out > matches9.g6
   Flow distances use edge cuts throughout. No external graph libraries. */
#include <stdint.h>
#include <stdio.h>
#include <inttypes.h>
#include <string.h>
#include <stdlib.h>
#define N 11
#define LCM 2520
static int index1[1<<N], weight[1<<N], cut[1<<N], linkto[1<<N];
static int n,adj[N],full;
static int parse(const char *s){
    n=(unsigned char)s[0]-63;
    if(n<3||n>N||strlen(s)!=(size_t)(1+(n*(n-1)/2+5)/6))return 0;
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
/* The first cut separating a pair in increasing order of size is a
   minimum cut for it. Maintain blocks of as yet unseparated vertices. */
static int inverse_sum(int live){
    int head[N]={0},deg[N],parts[N],b=1,tot=0,dmax=0;
    for(int i=0;i<n;i++){
        deg[i]=weight[adj[i]&live];
        if((live&(1<<i))&&deg[i]>dmax)dmax=deg[i];
    }
    /* Include exactly one side per cut by excluding a fixed vertex. */
    int u=live&(live-1);
    for(int s=0;(s=(s-u)&u)!=0;){
        int z=s&(s-1),i=index1[s-z];
        int c=cut[z]+deg[i]-2*weight[adj[i]&z];
        cut[s]=c;
        if(c==0)return -1;
        if(c<dmax){linkto[s]=head[c];head[c]=s;}
    }
    parts[0]=live;
    int unassigned=weight[live]*(weight[live]-1)/2;
    for(int c=1;c<dmax;c++)for(int s=head[c];s;s=linkto[s]){
        int old=b;
        for(int j=0;j<old;j++){
            int t=parts[j]&s;
            if(t && t!=parts[j]){
                parts[b++]=t;
                parts[j]^=t;
                int pairs=weight[t]*weight[parts[j]];
                tot+=pairs*(LCM/c);
                unassigned-=pairs;
            }
        }
        if(!unassigned)return tot;
    }
    /* Singleton cuts give dmax as a universal upper bound. */
    if(!dmax)return -1;
    return tot+unassigned*(LCM/dmax);
}
int main(void){
    char line[1024];
    uint64_t count=0,ok=0;
    for(int i=0;i<N;i++)index1[1<<i]=i;
    for(int i=1;i<(1<<N);i++)weight[i]=1+weight[i&(i-1)];
    while(fgets(line,sizeof line,stdin)){
        line[strcspn(line,"\r\n")]=0;
        if(!*line)continue;
        if(!parse(line)){fputs("invalid input\n",stderr);return 2;}
        count++;
        int f=inverse_sum(full),i=0;
        if(f<0)continue;
        for(;i<n;i++)if(inverse_sum(full^(1<<i))!=f)break;
        if(i==n){puts(line);ok++;}
    }
    fprintf(stderr,"input=%" PRIu64 "  accepted=%" PRIu64 "\n",count,ok);
    return 0;
}
