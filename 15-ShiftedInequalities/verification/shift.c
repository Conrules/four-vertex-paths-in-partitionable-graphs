/* For simple graph6 records of orders 2..11.  gcc -O3 -std=c99 allcuts.c
   Example: geng -q -c 9 | ./a.out > bad9.g6
   Compute cut weights by threshold equivalence classes. */
#include <stdint.h>
#include <stdio.h>
#include <inttypes.h>
#include <string.h>
#include <stdlib.h>
#define N 11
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
/* At level c each new split of an equivalence class adds exactly
   one cut weight c. Return -1 if input is disconnected. */
static int max_defect(void){
    int head[N]={0},deg[N],parts[N],b=1,dmax=0,w[N]={0};
    for(int i=0;i<n;i++){
        deg[i]=weight[adj[i]];
        if(deg[i]>dmax)dmax=deg[i];
    }
    for(int s=1;s<(1<<(n-1));s++){
        int z=s&(s-1),i=index1[s-z];
        int c=cut[z]+deg[i]-2*weight[adj[i]&z];
        cut[s]=c;
        if(c==0)return -1;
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
    int prefix=0,largest=0;
    for(int k=1;k<n;k++){
        prefix+=w[k];
        int x=prefix-k*k;
        for(int i=k+1;i<n;i++)x-=w[i]-1<k?w[i]-1:k;
        if(x>largest)largest=x;
    }
    return largest;
}
int main(void){
    char line[1024];
    uint64_t count=0,ok=0;
    int worst=0;
    for(int i=0;i<N;i++)index1[1<<i]=i;
    for(int i=1;i<(1<<N);i++)weight[i]=1+weight[i&(i-1)];
    while(fgets(line,sizeof line,stdin)){
        line[strcspn(line,"\r\n")]=0;
        if(!*line)continue;
        if(!parse(line)){fputs("invalid input\n",stderr);return 2;}
        count++;
        int d=max_defect();
        if(d<0){fputs("disconnected input\n",stderr);return 3;}
        if(d){puts(line);ok++;if(d>worst)worst=d;}
    }
    fprintf(stderr,"connected=%" PRIu64 "  violations=%" PRIu64 "  max=%d\n",count,ok,worst);
    return 0;
}
