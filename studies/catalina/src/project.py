"""Small, single-trial reference implementation on caller-supplied stamps.

Use eight pre-registered local frames. The two stamps in a frame are distinct
places on the sky. The first four frames have an on-source template in stamp
zero and the last four in stamp one. Supply None for a discarded frame. This
module does no astrometric search, catalog access, registration or file I/O.
The definitions and the input units are in docs/methods.md.
"""
from dataclasses import dataclass
from math import cos, erf, fsum, isfinite, pi, sin, sqrt
from operator import mul
from .detector import OFF_THRESHOLD, measure


@dataclass(frozen=True)
class Frame:
    stamps: tuple      # two sky-subtracted, flat 81-element ADU arrays, x fastest
    fixed: tuple       # two (x,y) pairs, in pixels relative to the central pixel
    moving: tuple      # the supplied (x,y) for this exposure's on-source stamp
    jacobian: tuple    # 2 x 2, local sky displacement to image pixels per arcsec
    sigma: float       # pre-integration Gaussian sigma, pixels
    sky_noise: float   # ADU
    gain: float        # electrons per ADU
    response: float    # ADU per unit source flux
    jitter: float      # registration scatter in pixels

    def validate(self):
        if len(self.stamps)!=2 or any(len(a)!=81 for a in self.stamps):
            raise ValueError("Two flattened nine by nine stamps required")
        scalars = (self.sigma, self.sky_noise, self.gain, self.response, self.jitter)
        if not all(map(isfinite,scalars)) or min(scalars[:4])<=0 or self.jitter<0:
            raise ValueError("Invalid exposure calibration")
        for stamp in self.stamps:
            if not all(map(isfinite,stamp)):
                raise ValueError("Invalid data, mask the whole frame first")
        if len(self.fixed)!=2 or len(self.jacobian)!=2:
            raise ValueError("Invalid geometry")
        for pt in (*self.fixed, self.moving, *self.jacobian):
            if len(pt)!=2 or not all(map(isfinite,pt)):
                raise ValueError("Invalid local pixel coordinates")


def _dot(x, y):
    return fsum(map(mul,x,y))


def _flatten(vectors):
    return [x for a in vectors for x in a]


def _unit(a):
    s = sqrt(_dot(a,a))
    if not s:
        raise ValueError("No template support")
    return [v/s for v in a]


def _psf(frame, center, width=1.0):
    def weights(mid):
        scale = sqrt(2.)*width*frame.sigma
        edge = [erf((i-4.5-mid)/scale) for i in range(10)]
        return [(b-a)/2 for a,b in zip(edge,edge[1:])]
    xw,yw = map(weights,center)
    point = [x*y for y in yw for x in xw]
    # Remove the orthogonal sky modes 1, x and y, exactly on a centered 9x9.
    avg = fsum(point)/81
    slope_x = fsum(v*(j%9-4) for j,v in enumerate(point))/540
    slope_y = fsum(v*(j//9-4) for j,v in enumerate(point))/540
    scale = frame.response/frame.sky_noise
    return [scale*(v-avg-slope_x*(j%9-4)-slope_y*(j//9-4)) for j,v in enumerate(point)]


def _solve_spd(matrix, rhs):
    """Cholesky solve of the small positive definite nuisance normal matrix."""
    n = len(rhs)
    L = [[0.0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            a = matrix[i][j] - _dot(L[i][:j],L[j][:j])
            L[i][j] = sqrt(a) if i==j else a/L[j][j]
    answer = list(rhs)
    for i in range(n):
        answer[i] = (answer[i]-_dot(L[i][:i],answer[:i]))/L[i][i]
    for i in reversed(range(n)):
        answer[i] = (answer[i]-fsum(L[j][i]*answer[j] for j in range(i+1,n)))/L[i][i]
    return answer


def _remove_static(m, columns, ridge):
    G = [[0.]*len(columns) for _ in columns]
    for i,column in enumerate(columns):
        for j in range(i+1):
            G[i][j] = _dot(column,columns[j])
        G[i][i] += ridge
    fit = _solve_spd(G,[_dot(m,a) for a in columns])
    return [v-_dot(z,fit) for v,z in zip(m,zip(*columns))]


def _static(frames,site,dx,dy,width=1.,opposite=False):
    columns = []
    for j,f in enumerate(frames):
        if f is None or (opposite and j//4 == site):
            columns.append([0.]*81)
        else:
            xy = [x+a*dx+b*dy for x,(a,b) in zip(f.fixed[site],f.jacobian)]
            columns.append(_psf(f,xy,width))
    return _flatten(columns)


def _gradient(v,step):
    for k in range(81):
        loc = (k//step)%9
        a = k-step if loc else k
        b = k+step if loc<8 else k
        yield (v[b]-v[a]) * (1. if loc in (0,8) else .5)


def _additional(frames,template,y):
    shot,relative,alignment = 0.,0.,0.
    for k,f in enumerate(frames):
        if f is None:
            continue
        window = slice(k*81,(k+1)*81)
        t,d = template[window],y[window]
        shot += fsum(a*a*max(b-1,0) for a,b in zip(t,d))/(f.gain*f.sky_noise)
        relative += (.03*_dot(t,d))**2
        for stride in (1,9):
            alignment += (f.jitter*_dot(_gradient(t,stride),d))**2
    return shot, relative, alignment


def project(frames):
    """Return the (information, moments, static scores) consumed by measure()."""
    if len(frames)!=8 or min(sum(f is not None for f in group)
                             for group in (frames[:4],frames[4:]))<3:
        raise ValueError("At least three supported exposures per night")
    for f in frames:
        if f is not None:
            f.validate()
    info, moments, support, values = {"P":0.}, {"P":0.}, [], []
    for site,idx in enumerate(("1","2")):
        y = _flatten(([v/f.sky_noise for v in f.stamps[site]] if f else [0.]*81)
                     for f in frames)
        m = _flatten(_psf(f,f.moving) if f and j//4==site else [0.]*81
                     for j,f in enumerate(frames))
        s = _static(frames,site,0.,0.)
        factor = _dot(m,s)/_dot(s,s)
        p = [u-a*factor for u,a in zip(m,s)]
        info["P"] += _dot(p,p)
        moments["P"] += _dot(p,y)
        scene = [_static(frames,site,i*1.52,j*1.52)
                 for i in range(-3,4) for j in range(-3,4)]
        d = _remove_static(m,scene,max(1e-12,_dot(s,s)/225))
        for label,template in (("K",m),("D",d)):
            info[label+idx] = _dot(template,m)
            moments[label+idx] = _dot(template,y)
        ref = max(_dot(_unit(_static(frames,site,x*1.90,b*1.90,opposite=True)),y)
                  for x in range(-2,3) for b in range(-2,3))
        moments["off"+idx] = ref
        selected = d if ref>=OFF_THRESHOLD else m
        extra = _additional(frames,selected,y)
        for tag,term in zip(("shot","response","registration"),extra):
            moments[tag+idx] = term
        sparse = [s]
        for j in range(8):
            angle = pi*j/4
            sparse.append(_static(frames,site,1.292*cos(angle),1.292*sin(angle)))
        sparse.append(_static(frames,site,0.,0.,width=1.7))
        for candidate in sparse:
            z = _unit(candidate)
            support.append(_dot(m,z))
            values.append(_dot(y,z))
    norm = sqrt(info["K1"]+info["K2"])
    info.update({"rho"+str(j):a/norm for j,a in enumerate(support)})
    return info,moments,values


def evaluate(frames):
    """Return K, P, J, D and W statistics plus the shared high-reference flag."""
    return measure(*project(frames))
