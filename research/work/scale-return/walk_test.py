"""封闭交换门的单包核验。仅一个运动粒子，一个固定位 X 与一个随行载荷。

X=1 代表 |寄存器+1,载荷空白>，X=0 代表 |寄存器空白,载荷+1>。
每次跨 0→1 键执行 SWAP，反方向执行其逆。其余边只平移。
从 j≤0 支撑、X=1 出发，在整线上 X=1 当且仅当 j≤0。因而去规
后可以用自由传播，读 X 时须把位置对标签的依赖恢复。单个波包
测试的是阶跃分量。它没有重构任何连续的到达时刻分布。标号恢复
只指 X 和载荷，没有要求运动波包回到原处、全宇宙回到原态。

两种边界严格分开。
(1) 巨大周期盒 Q 只是整线概率的数值近似，0 的左边包括 0。
    坐标 −Q/2,…,Q/2−1。令 R=NL，输入支撑 |j+R|≤w。
    取 D=Q/2−R−ceil(w)−2，确保 D≥4 t_max。去共同相位后，
    K=(U+U†)/2 范数≤1。每乘一次 K 最多移动一格，因此 Taylor
    前 D 项在两种空间中完全相同。两尾向量差范数至多
    2 t_max^D / D! ≤ 2 (e/4)^D，使用酉演化的积分余项。
    对重心，n 次幂项的位置范数至多 R+ceil(w)+n，在上述比较中
    给绝对收敛的加权尾和。还独立验证无限线精确重心
    −R+t〈sin k〉。盒内数值误差主要来自浮点舍入，不能把小于
    舍入量的读数说成恰好为零。
(2) 周长 M 的真实环保留 SWAP。双覆盖坐标 y mod 2M，1,…,M 对应
    X=0，M+1,…,2M 对应 X=1，两片 y mod M 都是物理位置。
    双覆盖自由平移在 0 和 M 的后继边切换标签。读取必须区分两片，
    不能按 y mod M 合并后仅用位于键的哪边判断。另建小环的直接
    位置×标签矩阵来独立核验双覆盖，含反向逆门。
    t=R+N 在首次越键以后，t=R+M+N 在第二次越键以后。后一日期
    s=1+M/N 增至无穷，不能从逐个固定 s 的收敛推断无限未来。

计算采用 ℏ=1，H=I−K。动量展开的右移乘子 exp(−ik)，载波 i^j
所在的 k=π/2 群速为 +1。整数 t 的刚性参照波形为 exp(−it)i^t
乘平移 t 格的初态，由 |q−sin q|≤|q|³/6 得到谱范数误差上界。
当刚性参照波形全在正确标签中，错误概率不超过该范数误差的平方。
"""
import math
import numpy as np
from scipy.fft import fft, ifft, fftfreq
from scipy.integrate import quad
from scipy.linalg import expm

def near(x,y,tol=1e-11):
    np.testing.assert_allclose(x,y,rtol=0,atol=tol)

def tiny_ring():
    # Build U on physical states in order (x, j mod M), j=0,...,M-1.
    # This basis is deliberately different from the order on the cover.
    m=12
    u=np.zeros((2*m,2*m))
    for x in (0,1):
        for j in range(m):
            y=x ^ int(j==0)
            u[y*m+(j+1)%m,x*m+j]=1.
    eye=np.eye(2*m)
    near(u.T@u,eye)
    near(np.linalg.matrix_power(u,m),np.roll(eye,m,axis=0))
    near(np.linalg.matrix_power(u,2*m),eye)
    h=eye-(u+u.T)/2
    j=np.arange(2*m)
    x=((j==0)|(j>m)).astype(int)
    phys=m*x+j%m
    near(np.sort(phys),j)
    v=(1+j)*np.exp(.017j*j*j)
    v/=np.linalg.norm(v)
    for t in (.2,7.,27.3):
        direct=expm(-1j*t*h)@v
        scalar=ifft(fft(v[phys])*np.exp(-1j*t*(1-np.cos(2*np.pi*fftfreq(2*m)))))
        near(direct[phys],scalar)
        near(np.sum(abs(direct[m:])**2),np.sum(abs(scalar[x==1])**2))
    print('Physical 12-site SWAP ring and double cover agree, including reverse propagation.')

# Smooth real compact support on [-1,1]. The discrete packet is normalized again.
C=1/math.sqrt(quad(lambda u:math.exp(-2*u*u/(1-u*u)) if abs(u)<1 else 0.,
                   -1,1,epsabs=2e-14,epsrel=2e-14)[0])

def packet(n,r):
    w=n**(2/3)
    j=np.arange(-math.ceil(w)+1,math.ceil(w))
    u=j/w
    b=C*np.exp(-u*u/(1-u*u))/math.sqrt(w)
    near(np.linalg.norm(b),1.,1.e-8)
    b/=np.linalg.norm(b)
    near(j@(b*b),0.)
    speed=np.dot(b[1:],b[:-1])
    j=j-r
    return j,b*(1j**(j%4)),speed

def trial(n):
    L=round(n**.25)
    assert L**4==n
    r=n*L
    m=4*round(n**1.5/4)
    w=n**(2/3)
    assert 0<w<n and n<m-w and r+w<m and m%4==0
    times=(r-n,r,r+n,r+m+n)
    q=1<<(2*(r+math.ceil(w)+4*max(times)+4)).bit_length()
    d=q//2-r-math.ceil(w)-2
    assert d>=4*max(times) and math.log(2)+d*math.log(math.e/4)<-100
    js,b,speed=packet(n,r)
    assert np.all((js<=0)&(js> -m))
    assert 0<1-speed<2/w**2

    def evolve(size,ring):
        initial=np.zeros(size,complex)
        initial[js%size]=b
        k=2*np.pi*fftfreq(size)
        h=1-np.cos(k)
        coeff=fft(initial)
        offset=(k-np.pi/2+np.pi)%(2*np.pi)-np.pi
        dispersion=np.linalg.norm(coeff*offset**3)/(6*math.sqrt(size))
        pos=np.arange(size)
        mask=(pos==0)|(pos>m) if ring else (pos==0)|(pos>=size//2)
        if ring:
            assert size==2*m and mask.sum()==m
        else:
            pos[pos>=size//2]-=size
        assert np.all(mask[js%size])
        results=[]
        for idx,t in enumerate(times):
            state=ifft(coeff*np.exp(-1j*t*h))
            p=abs(state)**2
            near(p.sum(),1.)
            x1=p[mask].sum()
            x0=p[~mask].sum()
            # Evaluate the small probability directly, without subtracting from 1.
            x_error=(x0 if idx==0 or (ring and idx==3) else x1)
            if idx==1:
                x_error=abs(x1-.5)
            reference=np.roll(initial,t)*(1j**(t%4))*np.exp(-1j*t)
            err=np.linalg.norm(state-reference)
            assert err<=t*dispersion+1.e-9
            if idx!=1:
                assert x_error<=err**2+1.e-12
            center=None
            if not ring:
                center=pos@p
                near(center,-r+t*speed,1.e-6)
                if idx<3:
                    assert abs(center/n-(idx-1))<.006
            results.append((float(x1),float(x_error),center))
        return results

    line=evolve(q,False)
    cycle=evolve(2*m,True)
    for idx in range(3):
        near(line[idx][0],cycle[idx][0],1.e-10)
    assert line[0][1]<1.e-10 and line[2][1]<1.e-5 and line[1][1]<.02
    assert line[3][0]<1.e-6 and cycle[3][1]<.001
    print('N=%d L=%d M=%d Q=%d t_return=%d'%(n,L,m,q,times[-1]))
    print('  line centers/N s=-1,0,1  %+.7f %+.7f %+.7f'%tuple(z[2]/n for z in line[:3]))
    print('  line X s=-1,0,1           %.7f %.7f %.6g'%tuple(z[0] for z in line[:3]))
    print('  second crossing, line X=%.6g ring X=%.8f ring restore error=%.6g'
          %(line[3][0],cycle[3][0],cycle[3][1]))
    return (line[2][1],cycle[3][1],abs(line[2][2]/n-1))

if __name__=='__main__':
    tiny_ring()
    values=np.asarray([trial(n) for n in (256,625,1296)])
    assert np.all(np.diff(values,axis=0)<0)
    print('Three finite tests passed. The returning window moves to infinity with N.')
