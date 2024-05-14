#include <stdio.h>

float genbet(float aa, float bb)
/*
**********************************************************************
     float genbet(float aa,float bb)
               GeNerate BETa random deviate
                              Function
     Returns a single random deviate from the beta distribution with
     parameters A and B.  The density of the beta is
               x^(a-1) * (1-x)^(b-1) / B(a,b) for 0 < x < 1
                              Arguments
     aa --> First parameter of the beta distribution

     bb --> Second parameter of the beta distribution

                              Method
     R. C. H. Cheng
     Generating Beta Variatew with Nonintegral Shape Parameters
     Communications of the ACM, 21:317-322  (1978)
     (Algorithms BB and BC)
**********************************************************************
*/
{
#define expmax 89.0
#define infnty 1.0E38
    static float olda = -1.0;
    static float oldb = -1.0;
    static float genbet, a, alpha, b, beta, delta, gamma, k1, k2, r, s, t, u1, u2, v, w, y, z;
    static long qsame;

    qsame = olda == aa && oldb == bb;
    if (qsame)
        goto S20;
    if (!(aa <= 0.0 || bb <= 0.0))
        goto S10;
    fputs(" AA or BB <= 0 in GENBET - Abort!", stderr);
    fprintf(stderr, " AA: %16.6E BB %16.6E\n", aa, bb);
    exit(1);
S10:
    olda = aa;
    oldb = bb;
S20:
    if (!(min(aa, bb) > 1.0))
        goto S100;
    /*
         Alborithm BB
         Initialize
    */
    if (qsame)
        goto S30;
    a = min(aa, bb);
    b = max(aa, bb);
    alpha = a + b;
    beta = sqrt((alpha - 2.0) / (2.0 * a * b - alpha));
    gamma = a + 1.0 / beta;
S30:
S40:
    u1 = ranf();
    /*
         Step 1
    */
    u2 = ranf();
    v = beta * log(u1 / (1.0 - u1));
    if (!(v > expmax))
        goto S50;
    w = infnty;
    goto S60;
S50:
    w = a * exp(v);
S60:
    z = pow(u1, 2.0) * u2;
    r = gamma * v - 1.3862944;
    s = a + r - w;
    /*
         Step 2
    */
    if (s + 2.609438 >= 5.0 * z)
        goto S70;
    /*
         Step 3
    */
    t = log(z);
    if (s > t)
        goto S70;
    /*
         Step 4
    */
    if (r + alpha * log(alpha / (b + w)) < t)
        goto S40;
S70:
    /*
         Step 5
    */
    if (!(aa == a))
        goto S80;
    genbet = w / (b + w);
    goto S90;
S80:
    genbet = b / (b + w);
S90:
    goto S230;
S100:
    /*
         Algorithm BC
         Initialize
    */
    if (qsame)
        goto S110;
    a = max(aa, bb);
    b = min(aa, bb);
    alpha = a + b;
    beta = 1.0 / b;
    delta = 1.0 + a - b;
    k1 = delta * (1.38889E-2 + 4.16667E-2 * b) / (a * beta - 0.777778);
    k2 = 0.25 + (0.5 + 0.25 / delta) * b;
S110:
S120:
    u1 = ranf();
    /*
         Step 1
    */
    u2 = ranf();
    if (u1 >= 0.5)
        goto S130;
    /*
         Step 2
    */
    y = u1 * u2;
    z = u1 * y;
    if (0.25 * u2 + z - y >= k1)
        goto S120;
    goto S170;
S130:
    /*
         Step 3
    */
    z = pow(u1, 2.0) * u2;
    if (!(z <= 0.25))
        goto S160;
    v = beta * log(u1 / (1.0 - u1));
    if (!(v > expmax))
        goto S140;
    w = infnty;
    goto S150;
S140:
    w = a * exp(v);
S150:
    goto S200;
S160:
    if (z >= k2)
        goto S120;
S170:
    /*
         Step 4
         Step 5
    */
    v = beta * log(u1 / (1.0 - u1));
    if (!(v > expmax))
        goto S180;
    w = infnty;
    goto S190;
S180:
    w = a * exp(v);
S190:
    if (alpha * (log(alpha / (b + w)) + v) - 1.3862944 < log(z))
        goto S120;
S200:
    /*
         Step 6
    */
    if (!(a == aa))
        goto S210;
    genbet = w / (b + w);
    goto S220;
S210:
    genbet = b / (b + w);
S230:
S220:
    return genbet;
#undef expmax
#undef infnty
}

float ranf(void)
/*
**********************************************************************
     float ranf(void)
                RANDom number generator as a Function
     Returns a random floating point number from a uniform distribution
     over 0 - 1 (endpoints of this interval are not returned) using the
     current generator
     This is a transcription from Pascal to Fortran of routine
     Uniform_01 from the paper
     L'Ecuyer, P. and Cote, S. "Implementing a Random Number Package
     with Splitting Facilities." ACM Transactions on Mathematical
     Software, 17:98-111 (1991)
**********************************************************************
*/
{
    static float ranf;
    /*
         4.656613057E-10 is 1/M1  M1 is set in a data statement in IGNLGI
          and is currently 2147483563. If M1 changes, change this also.
    */
    ranf = ignlgi() * 4.656613057E-10;
    return ranf;
}

long ignlgi(void)
/*
**********************************************************************
     long ignlgi(void)
               GeNerate LarGe Integer
     Returns a random integer following a uniform distribution over
     (1, 2147483562) using the current generator.
     This is a transcription from Pascal to Fortran of routine
     Random from the paper
     L'Ecuyer, P. and Cote, S. "Implementing a Random Number Package
     with Splitting Facilities." ACM Transactions on Mathematical
     Software, 17:98-111 (1991)
**********************************************************************
*/
{
#define numg 32L
    extern void gsrgs(long getset, long *qvalue);
    extern void gssst(long getset, long *qset);
    extern void gscgn(long getset, long *g);
    extern void inrgcm(void);
    extern long Xm1, Xm2, Xa1, Xa2, Xcg1[], Xcg2[];
    extern long Xqanti[];
    static long ignlgi, curntg, k, s1, s2, z;
    static long qqssd, qrgnin;
    /*
         IF THE RANDOM NUMBER PACKAGE HAS NOT BEEN INITIALIZED YET, DO SO.
         IT CAN BE INITIALIZED IN ONE OF TWO WAYS : 1) THE FIRST CALL TO
         THIS ROUTINE  2) A CALL TO SETALL.
    */
    gsrgs(0L, &qrgnin);
    if (!qrgnin)
        inrgcm();
    gssst(0, &qqssd);
    if (!qqssd)
        setall(1234567890L, 123456789L);
    /*
         Get Current Generator
    */
    gscgn(0L, &curntg);
    s1 = *(Xcg1 + curntg - 1);
    s2 = *(Xcg2 + curntg - 1);
    k = s1 / 53668L;
    s1 = Xa1 * (s1 - k * 53668L) - k * 12211;
    if (s1 < 0)
        s1 += Xm1;
    k = s2 / 52774L;
    s2 = Xa2 * (s2 - k * 52774L) - k * 3791;
    if (s2 < 0)
        s2 += Xm2;
    *(Xcg1 + curntg - 1) = s1;
    *(Xcg2 + curntg - 1) = s2;
    z = s1 - s2;
    if (z < 1)
        z += (Xm1 - 1);
    if (*(Xqanti + curntg - 1))
        z = Xm1 - z;
    ignlgi = z;
    return ignlgi;
#undef numg
}

void gsrgs(long getset, long *qvalue)
/*
**********************************************************************
     void gsrgs(long getset,long *qvalue)
               Get/Set Random Generators Set
     Gets or sets whether random generators set (initialized).
     Initially (data statement) state is not set
     If getset is 1 state is set to qvalue
     If getset is 0 state returned in qvalue
**********************************************************************
*/
{
    static long qinit = 0;

    if (getset == 0)
        *qvalue = qinit;
    else
        qinit = *qvalue;
}

void gssst(long getset, long *qset)
/*
**********************************************************************
     void gssst(long getset,long *qset)
          Get or Set whether Seed is Set
     Initialize to Seed not Set
     If getset is 1 sets state to Seed Set
     If getset is 0 returns T in qset if Seed Set
     Else returns F in qset
**********************************************************************
*/
{
    static long qstate = 0;
    if (getset != 0)
        qstate = 1;
    else
        *qset = qstate;
}
void gscgn(long getset, long *g)
/*
**********************************************************************
     void gscgn(long getset,long *g)
                         Get/Set GeNerator
     Gets or returns in G the number of the current generator
                              Arguments
     getset --> 0 Get
                1 Set
     g <-- Number of the current random number generator (1..32)
**********************************************************************
*/
{
#define numg 32L
    static long curntg = 1;
    if (getset == 0)
        *g = curntg;
    else
    {
        if (*g < 0 || *g > numg)
        {
            fputs(" Generator number out of range in GSCGN", stderr);
            exit(0);
        }
        curntg = *g;
    }
#undef numg
}

void inrgcm(void)
/*
**********************************************************************
     void inrgcm(void)
          INitialize Random number Generator CoMmon
                              Function
     Initializes common area  for random number  generator.  This saves
     the  nuisance  of  a  BLOCK DATA  routine  and the  difficulty  of
     assuring that the routine is loaded with the other routines.
**********************************************************************
*/
{
#define numg 32L
    extern void gsrgs(long getset, long *qvalue);
    extern long Xm1, Xm2, Xa1, Xa2, Xa1w, Xa2w, Xa1vw, Xa2vw;
    extern long Xqanti[];
    static long T1;
    static long i;
    /*
         V=20;                            W=30;
         A1W = MOD(A1**(2**W),M1)         A2W = MOD(A2**(2**W),M2)
         A1VW = MOD(A1**(2**(V+W)),M1)    A2VW = MOD(A2**(2**(V+W)),M2)
       If V or W is changed A1W, A2W, A1VW, and A2VW need to be recomputed.
        An efficient way to precompute a**(2*j) MOD m is to start with
        a and square it j times modulo m using the function MLTMOD.
    */
    Xm1 = 2147483563L;
    Xm2 = 2147483399L;
    Xa1 = 40014L;
    Xa2 = 40692L;
    Xa1w = 1033780774L;
    Xa2w = 1494757890L;
    Xa1vw = 2082007225L;
    Xa2vw = 784306273L;
    for (i = 0; i < numg; i++)
        *(Xqanti + i) = 0;
    T1 = 1;
    /*
         Tell the world that common has been initialized
    */
    gsrgs(1L, &T1);
#undef numg
}
void setall(long iseed1, long iseed2)
/*
**********************************************************************
     void setall(long iseed1,long iseed2)
               SET ALL random number generators
     Sets the initial seed of generator 1 to ISEED1 and ISEED2. The
     initial seeds of the other generators are set accordingly, and
     all generators states are set to these seeds.
     This is a transcription from Pascal to Fortran of routine
     Set_Initial_Seed from the paper
     L'Ecuyer, P. and Cote, S. "Implementing a Random Number Package
     with Splitting Facilities." ACM Transactions on Mathematical
     Software, 17:98-111 (1991)
                              Arguments
     iseed1 -> First of two integer seeds
     iseed2 -> Second of two integer seeds
**********************************************************************
*/
{
#define numg 32L
    extern void gsrgs(long getset, long *qvalue);
    extern void gssst(long getset, long *qset);
    extern void gscgn(long getset, long *g);
    extern long Xm1, Xm2, Xa1vw, Xa2vw, Xig1[], Xig2[];
    static long T1;
    static long g, ocgn;
    static long qrgnin;
    T1 = 1;
    /*
         TELL IGNLGI, THE ACTUAL NUMBER GENERATOR, THAT THIS ROUTINE
          HAS BEEN CALLED.
    */
    gssst(1, &T1);
    gscgn(0L, &ocgn);
    /*
         Initialize Common Block if Necessary
    */
    gsrgs(0L, &qrgnin);
    if (!qrgnin)
        inrgcm();
    *Xig1 = iseed1;
    *Xig2 = iseed2;
    initgn(-1L);
    for (g = 2; g <= numg; g++)
    {
        *(Xig1 + g - 1) = mltmod(Xa1vw, *(Xig1 + g - 2), Xm1);
        *(Xig2 + g - 1) = mltmod(Xa2vw, *(Xig2 + g - 2), Xm2);
        gscgn(1L, &g);
        initgn(-1L);
    }
    gscgn(1L, &ocgn);
#undef numg
}
