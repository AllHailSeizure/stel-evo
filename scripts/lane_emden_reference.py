"""Independent fixed-step second-order Lane–Emden formulation (no solver imports)."""
import math


def integrate_reference(n, h, cutoff=10.):
    x=h
    t=1-x*x/6+n*x**4/120
    v=-x/3+n*x**3/30
    profile=[(0.,1.,0.),(x,t,v)]

    def slope(x,t,v):
        source = 1 if n==0 else math.copysign(abs(t)**n,t)
        return v, -2*v/x-source

    while x < cutoff:
        step=min(h,cutoff-x)
        a,b=slope(x,t,v)
        c,d=slope(x+step/2,t+step*a/2,v+step*b/2)
        e,f=slope(x+step/2,t+step*c/2,v+step*d/2)
        g,j=slope(x+step,t+step*e,v+step*f)
        T=t+step*(a+2*c+2*e+g)/6
        V=v+step*(b+2*d+2*f+j)/6
        if T<=0:
            q=t/(t-T)
            r=x+step*q
            profile.append((r,0.,v+q*(V-v)))
            return profile, True
        x+=step
        t,v=T,V
        profile.append((x,t,v))
    return profile, False


def surface_reference(n, h):
    profile, found=integrate_reference(n,h)
    if not found:
        raise ValueError("no finite surface in reference domain")
    r,_,v=profile[-1]
    return r,-r*r*v
