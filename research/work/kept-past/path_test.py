"""半直线两次受控写入，核验重复读窗的最坏误差与两种受控相位探针。

这是对 R32 与 O21–26 的加细。先给定相同读法下的理想品与实物。
钟 n=0,1,...，取无量纲时间 gt/ℏ，去掉共同 2I。沿 0→1 受控写 R，
沿 1→2 用 R 写 D，其余边为恒等，反向用伴随。把各站寄存器基底乘
此前各门的有序积即可退为自由邻接矩阵 A，真实哈密顿量 g(2I−A)
在此表象有界非负。固定后区 n≥2，理想寄存器即两门完成后的 Φ。
初始钟在 0，空白记忆为 0，两门用 CNOT，只传递经典标签，不复制
任意未知纯态。统一叠加输入给出的联合记录必须按实际纯态处理。
端点振幅 f_j(t)=i^j(j+1)J_{j+1}(2t)/t，来自半直线正弦变换。
渐近式与误差参照 https://dlmf.nist.gov/10.17.E3 。

仅在 [S,S+L] 允许读。任意有限辅助、相干反馈、测量结果全部保留，
查阅时间可密。脉冲不能跨内外区搬头，外区仅能施加 I_clock⊗W，
与理想读法相同。内区允许任意酉。最后迹掉钟，不按稀有成功后选择。
上界允许更一般的回写，但与回写后的理想品比较。下界只查第二位 D。
这些是检验权，不是假定静止后还能免费调度实验、产生探针或启动观测。

上界证明。消去外区共同操作后，外区重编号从 0 开始，真实态为
f_ext Φ+δ，δ(0)=0，δ'=iAδ+i|0〉b(u)，b 是实际过界源减 f₁(S+u)Φ，
范数≤2。记 M=sup‖δ‖，r=Σ_{n≥2} f̄_n δ_{n−2}。脉冲不改变 δ，
相邻项相消给 r'=i f̄₂ b−i f̄₁ δ₀。对任意长度≤H 的子段，H≥1，
取 N=ceil√H，s=±1，χ 在 [0,1] 为 1、[2,∞) 为 0 且 C²。取
q_j=s^j(j+1)χ(j/N)，p_j=s^j jχ(j/N)。范数均 O(N^1.5)，
(A−2s)q 和 (A−2s)p−s|0〉的范数均 O(N^-0.5)，直接二阶差分。
微分 e^{-2isu}〈q,δ〉和对应 p 的式子。得到调制 b 及 δ₀ 的积分
范数≤C M(N^1.5+H/√N)。故可取 C M H^0.75。将定阶 Bessel 两端
展开到 t^-2.5，余 O(t^-3.5)，分别分部积分。L≤S 时取 H=max(1,L)，
得 sup‖r‖≤C(M H^0.75 S^-1.5 + H S^-3.5)。L>S 时按 S+u 的倍增区间
求和，得到同式 H=S。归一性给 ‖δ‖²+‖Ψ_int‖²=|f₀|²+|f₁|²−2Re〈Φ,r〉，
故 M²、内区质量、sup‖r‖ 都是 O(S^-3 H^1.5)。迹掉钟后交叉算符只
含 r，联合迹距离也是该阶。不能把跨区外部干预或直接读取钟计入。

下界。固定输入 1，D=0 当且仅当 n<2。增加 |+〉辅助，辅助为 1
且 D=0 时施加相位势，令 A'=A+λ(P₀+P₁)，λ=(3−√5)/2。理想 D=1，
读到辅助 |−〉 的概率为零。实物给 ‖(exp(iA'L)−exp(iAL))f(S)‖²/4。
这是非破坏型受控读相位，允许用有限串小相位脉冲逼近其概率。
Schur 补及 Duhamel 使上式等于 w'(E) 下 λ∫₀ᴸ exp(−iEu)
[f₀(S+u)+(E−λ)f₁(S+u)]du 的模方平均除四，w'(E)=w(E)/
|(E−λ)(E−λ−m(E))−1|²，w(E)=√(4−E²)/(2π)，m(E)=E/2−iπw(E)。
门槛 (2−λ)(1−λ)=1，w'(2−h)~1/(π(2−λ)²√h)。上端无平方可和
本征向量，上方无极点因分母实式严格递增，下端由势非负排除。只读
R 时改用 A'=A+P₀、w'=w/(2−E)、去掉 f₁，领先常数相同。

记 B=SL/(S+L)。当 S,L 同时趋于无穷，x=B(2−E)，y=B/S，
u=Bv，调制正频积分的包络是 g_y(v)=(1+yv)^(-1.5) 在 0 至
1/(1−y) 上，其余为零。λ(1+2(2−λ))=2−λ，所以探针常数无关位置。
以 B^1.5/S³ 除概率，领先项是 (16π²)^−1∫₀∞ x^-0.5 |ĝ_y(x)|²dx。
沿 y 的收敛子列用 ‖g_y‖₁≤2 和 |ĝ_y|≤2/x 控制，y=1 时取极限。
负频端与 Bessel 余项的平方积分分别 O(S^-3√B)、O(B² S^-5)，
交叉项按 Cauchy 处理。对上式乘 exp(−εx) 后积分再令 ε↓0，
余弦核 √(π/2)|v−w|^-0.5，二重积分去核系数后恰为
4∫₀^{1/(1−y)} √v/(1+yv)^2.5 dv=8/3。得到探针概率渐近
B^1.5/S³ ÷(6√2 π^1.5)。L 有界时只查 D=0，其概率 |f₀|²+|f₁|²
是 Θ(S^-3)。因而联合最坏误差 Θ(S^-3 (1+min(S,L))^1.5)。
常数是特定探针的，未主张最坏常数。有限截断只复核有限窗口，
绝非用有限链冒充永久保证。
"""
import math
from functools import lru_cache
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.special import jv, roots_legendre

LAM=(3-math.sqrt(5))/2
LEAD=1/(6*math.sqrt(2)*math.pi**1.5)

def near(x,y,tol=1e-10):
    np.testing.assert_allclose(x,y,atol=tol,rtol=tol)

def f(j,t):
    return 1j**(np.asarray(j)%4)*(np.asarray(j)+1)*jv(np.asarray(j)+1,2*t)/t

def A(n):
    return sp.diags([np.ones(n-1),np.ones(n-1)],[-1,1],shape=(n,n),format='csr')

def step(H,t,x):
    return expm_multiply(1j*t*H,x,traceA=1j*t*H.diagonal().sum())

def check_path():
    n=96
    c1=np.eye(8)[:,[i^(2 if i&4 else 0) for i in range(8)]]
    c2=np.eye(8)[:,[i^(1 if i&2 else 0) for i in range(8)]]
    shift=sp.diags([np.ones(n-1)],[-1],shape=(n,n),format='csr')
    from0=sp.csr_matrix(([1.],([1],[0])),shape=(n,n))
    from1=sp.csr_matrix(([1.],([2],[1])),shape=(n,n))
    H=sp.kron(shift-from0-from1,np.eye(8))+sp.kron(from0,c1)+sp.kron(from1,c2)
    H=(H+H.T).tocsr()
    W=sp.block_diag([sp.eye(8),c1]+[c2@c1]*(n-2),format='csr')
    near((H-W@sp.kron(A(n),np.eye(8))@W.T).toarray(),0)
    phi=(np.eye(8)[0]+1j*np.eye(8)[4])/math.sqrt(2)
    init=np.kron(np.eye(n)[0],phi)
    for t in [.1,2.,6.,16.]:
        real=step(H,t,init).reshape(n,8)
        coeff=f(np.arange(n),t)
        expected=(W@np.kron(coeff,phi)).reshape(n,8)
        near(real,expected)
        near(np.linalg.norm(real),1)
        theta=np.array([np.linalg.norm(real[:k])**2 for k in [1,2]])
        near(theta,np.cumsum(abs(coeff[:2])**2))
    for t in np.linspace(200,1024,110):
        theta=2*t-3*np.pi/4
        leading=(np.cos(theta)**2+4*np.sin(theta)**2)/np.pi
        assert abs(t**3*np.sum(np.abs(f(np.arange(2),t))**2)-leading)<3/t
    print('CNOT pair, finite-window exact gauge and two-term amplitude check OK')

def chi(x):
    u=np.clip(x-1,0,1)
    return 1-u**3*(10+u*(-15+u*6))

def cutoff():
    for N in (1,2,4,16,64,256,1024):
        j=np.arange(2*N+4)
        for sign in (-1,1):
            for ell in (0,1):
                p=sign**j*(j+ell)*chi(j/N)
                e=A(len(j))@p-2*sign*p
                e[0]-=sign*(1-ell)
                assert np.linalg.norm(e)*np.sqrt(N)<20
                assert np.linalg.norm(p)<4*N**1.5
    print('Endpoint cutoff residuals N=1 through 1024 OK')

def actual(S,L,sites=2):
    n=int(2.8*(S+L))+72
    chain=A(n)
    potential=np.zeros(n)
    potential[:sites]=LAM if sites==2 else 1
    initial=f(np.arange(n),S)
    exact=f(np.arange(n),S+L)
    probe=step(chain+sp.diags(potential),L,initial)
    near(np.linalg.norm(exact),1)
    near(np.linalg.norm(probe),1)
    return np.linalg.norm(probe-exact)**2/4

@lru_cache(None)
def unit_gauss(n):
    x,w=roots_legendre(n)
    return (1+x)/2,w/2

def spectral(S,L,sites=2):
    # Energy 2cos(t) removes the integrable edge singularity.
    x,ww=unit_gauss(int(6*L)+128)
    th=x*np.pi
    E=2*np.cos(th)
    u,w=unit_gauss(int(4*L)+90)
    u=u*L;w=w*L
    kernel=np.exp(-1j*np.outer(E,u))
    F=kernel@(w*f(0,S+u))
    if sites==2:
        m=np.exp(-1j*th)
        W=2*np.sin(th)**2/np.abs((E-LAM)*(E-LAM-m)-1)**2
        F=LAM*(F+(E-LAM)*(kernel@(w*f(1,S+u))))
    else:
        W=2*np.cos(th/2)**2
    near(W@ww,1,1.e-9)
    return (W*ww)@(abs(F)**2)/4

def pulses():
    # Compare continuous blank-state phase with finitely many D-only operations.
    S,L=8.,3.
    n=128
    t0=f(np.arange(n),S)
    H=A(n)
    goal=step(H+sp.diags([LAM,LAM]+[0.]*(n-2)),L,t0)
    e,V=np.linalg.eigh(H.toarray())
    prev=1.
    for m in (16,32,64,128):
        K=(V*np.exp(1j*e*L/m))@V.T
        x=t0.copy()
        for _ in range(m):
            x[:2]*=np.exp(1j*LAM*L/m)
            x=K@x
        err=np.linalg.norm(x-goal)
        assert err<.55*prev
        prev=err
    print('Finite controlled phase pulses converge; 128-pulse residual %.7g'%prev)

# 固定扰动从零时刻起存在，写入器与其后的有源探测分开核算。
# D 有独立的空白标签即可使势对两个输入一样。改用整体 3I−A_λ 保正。
# 0≤λ≤1，p(t)=|c₀|²+|c₁|² 为读头仍空白概率，w_λ 如上。低于门槛
# 时两端 t^-1.5 系数向量 (1,±2−λ) 非平行，p=Θ(t^-3)。
# 高于门槛出现唯一上方束缚态，衰减因子 q，首两分量 b,ba，其余乘 q。
# a²−qa=1，λ=q+1/q−a(q)，正根严格给递减函数，负根在 λ>2。
# 因而 p→b⁴(1+a²)>0。临界 a=(1+√5)/2，p~(1+a²)/(πa⁴t)。
# 临界时合法主动读窗的最坏误差变为 Θ(S^-1 (1+min(S,L))^0.5)。
# 临界首项 K=(π)^−0.5 a^−2 exp(2it−iπ/4)t^-0.5 有
# f₀~K，f₁~aK，f₂~(a²−1)K=aK，故 r' 首项只含 b−δ₀。
# 取截断向量 h_j=χ(j/N)，范数 O(√N)，(A−2)h+|0〉范数 O(N^-1.5)，
# 同法得任一长度≤H 段调制的 b−δ₀ 的积分≤C M H^0.25。
# 次项 t^-1.5 用先前 O(M H^0.75) 的界，余 O(t^-2.5) 可直接积分。
# 归一性闭合给上界。下界用辅助相位将门槛势抵消，谱测度变为 w，
# 上端能量层 2−E≤1/min(L,S) 检出源 f₀+E f₁，获得相同阶。
# 短读窗只查一次空白即可。亚临界时原上界不变，探针把势调至门槛；
# 超临界时单读失败就有固定正下界。相变是更换自主写入器的比较。

def trapped(lam):
    from scipy.optimize import brentq
    q=brentq(lambda t:t+1/t-(t+math.sqrt(t*t+4))/2-lam,.001,1.)
    a=(q+math.sqrt(q*q+4))/2
    b2=1/(1+a*a/(1-q*q))
    return q,a,b2

def autonomous(lam,S,L):
    n=int(2.8*(S+L))+72
    V=sp.diags([1,1]+[0.]*(n-2))
    h=A(n)+lam*V
    z=np.zeros(n,complex);z[0]=1
    written=step(h,S,z)
    blank=np.linalg.norm(written[:2])**2
    if L==0:return blank,0.
    late=step(h,L,written)
    changed=step(A(n)+(LAM if lam<LAM else 0.)*V,L,written)
    return blank,np.linalg.norm(late-changed)**2/4

def phases():
    for N in (1,2,4,16,64,256,1024):
        j=np.arange(2*N+4)
        h=chi(j/N)
        z=A(len(j))@h-2*h;z[0]+=1
        assert np.linalg.norm(z)*N**1.5<10
        assert np.linalg.norm(h)<2*np.sqrt(N)
    a=2-LAM
    near(a*a-1,a)
    cp=(1+a*a)/(np.pi*a**4)
    for lam in (.15,LAM,.75):
        z=[]
        for S in (64.,128.,256.,512.):
            blank,witness=autonomous(lam,S,S if lam<=LAM else 0.)
            if lam==LAM:
                assert abs(blank*S/cp-1)<.04
                z.append(witness*np.sqrt(S))
            elif lam>LAM:
                q,v,b2=trapped(lam)
                pp=b2*b2*(1+v*v)
                assert abs(blank-pp)<.01
                z.append(blank)
            else:
                assert .03<blank*S**3<10
                z.append(witness*S**1.5)
        assert min(z)>0 and max(z)/min(z)<1.2
        print('constant bias %.8f: '%lam,('scaled witness' if lam<=LAM else 'blank probability'),np.round(z,6))

def run():
    phases()
    check_path()
    cutoff()
    pulses()
    for sites in (1,2):
        for S,L in [(1.7,2.9),(12.,3.7),(26.,32.),(12.,70.),(128.,64.)]:
            x,y=actual(S,L,sites),spectral(S,L,sites)
            near(x/y,1.,1.e-7)
        ratios=[]
        for S,L in ((128.,128.),(256.,256.),(512.,512.),(1024.,512.),(256.,512.)):
            p=actual(S,L,sites)
            B=S*L/(S+L)
            ratios.append(p*S**3/B**1.5/LEAD)
        print(('R' if sites==1 else 'D')+' measured/predicted witness asymptote',np.round(ratios,5))
        assert max(abs(np.asarray(ratios)-1.))<.08
    print('Duhamel and sparse time propagation agree. Threshold constant %.10f'%LEAD)

if __name__=='__main__':
    run()
