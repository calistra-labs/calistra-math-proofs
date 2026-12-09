#include <flint/arb.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
enum { PREC = 512 };
static int energy(const char *path, const char *bound) {
    FILE *fp = fopen(path, "r");
    if (!fp) return 1;
    int n = 0, N = 0, s = 0;
    char line[1024];
    while (fgets(line, sizeof(line), fp)) {
        if (sscanf(line, "n %d", &n) == 1 || sscanf(line, "N %d", &N) == 1 ||
            sscanf(line, "s %d", &s) == 1) continue;
        if (strcmp(line, "coord_format dd_hex\n") == 0) break;
    }
    if (n <= 0 || N <= 0 || s != n-2) return 1;
    arb_ptr x = _arb_vec_init((slong)n * N);
    arb_t a,b,norm,term,sum,limit;
    arb_init(a); arb_init(b); arb_init(norm); arb_init(term); arb_init(sum); arb_init(limit);
    for (int i=0; i<N; ++i) {
        arb_zero(norm);
        for (int j=0; j<n; ++j) {
            double hi,lo;
            if (fscanf(fp,"%la %la",&hi,&lo) != 2) return 1;
            arb_ptr v = x + i*n+j;
            arb_set_d(a,hi); arb_set_d(b,lo); arb_add(v,a,b,PREC);
            arb_addmul(norm,v,v,PREC);
        }
        arb_rsqrt(norm,norm,PREC);
        for (int j=0; j<n; ++j) arb_mul(x+i*n+j,x+i*n+j,norm,PREC);
    }
    fclose(fp);
    for (int i=0; i<N; ++i) for (int k=0; k<i; ++k) {
        arb_zero(norm);
        for (int j=0; j<n; ++j) {
            arb_sub(a,x+i*n+j,x+k*n+j,PREC);
            arb_addmul(norm,a,a,PREC);
        }
        if (!arb_is_positive(norm)) return 1;
        arb_rsqrt(term,norm,PREC);
        arb_pow_ui(term,term,(ulong)s,PREC);
        arb_add(sum,sum,term,PREC);
    }
    int pass = arb_set_str(limit,bound,PREC) == 0 && arb_lt(sum,limit);
    printf("Arb n=%d N=%d E=",n,N); arb_printn(sum,48,0);
    printf(" upper=%s %s\n",bound,pass?"PASS":"FAIL");
    _arb_vec_clear(x,(slong)n*N);
    arb_clear(a); arb_clear(b); arb_clear(norm); arb_clear(term); arb_clear(sum); arb_clear(limit);
    return !pass;
}
int main(int argc,char **argv) {
    if(argc!=3) return 2;
    arb_t v,lo,hi;
    arb_init(v); arb_init(lo); arb_init(hi);
    arb_set_si(v,-720); arb_exp(v,v,PREC);
    double old=0x1.32769b92ap-1039;
    arb_set_d(lo,old); arb_set_d(hi,nextafter(old,INFINITY));
    if(!arb_lt(lo,v) || !arb_lt(v,hi)) return 1;
    arb_set_ui(v,16); arb_div_ui(v,v,39,PREC);
    double clipped=0x1.a41a41a41a41ap-2;
    arb_set_d(lo,clipped); arb_set_d(hi,nextafter(clipped,INFINITY));
    if(!arb_lt(lo,v) || !arb_lt(v,hi)) return 1;
    puts("Arb brackets exp(-720) and 16/39 strictly between adjacent binary64 endpoints");
    arb_clear(v); arb_clear(lo); arb_clear(hi);
    return energy(argv[1],"35.1472867038") || energy(argv[2],"4.6450723547");
}
