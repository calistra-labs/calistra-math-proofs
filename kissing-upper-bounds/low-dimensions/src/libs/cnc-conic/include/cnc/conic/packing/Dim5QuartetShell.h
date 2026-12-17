#ifndef CNC_DIM5_QUARTET_SHELL_H
#define CNC_DIM5_QUARTET_SHELL_H

/* The initial six-edge deficit budget is 21/100. Layer m retains
   quartets with deficit strictly below (m/16)*(21/100). */
enum { D5Q_SHELL_LAYERS = 16 };

static inline int d5q_parse_layer(const char *s) {
    int value=0;
    if(!s || !*s) return 0;
    for(; *s; ++s) {
        if(*s<'0' || *s>'9') return 0;
        value=10*value+(*s-'0');
        if(value>D5Q_SHELL_LAYERS) return 0;
    }
    return value;
}

static inline void d5q_shell_mean(int layer,int *numerator,int *denominator) {
    /* 1/2 - (21/100)*(layer/16)/6 = (1600-7*layer)/3200. */
    const int n=1600-7*layer, d=3200;
    int a=n,b=d;
    while(b) { const int r=a%b; a=b; b=r; }
    *numerator=n/a; *denominator=d/a;
}
#endif
