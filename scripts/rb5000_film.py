"""Render the approved 110 x 110 experiment from saved measurements, offline."""
import math
import subprocess
import wave
from functools import lru_cache
import numpy as np
from PIL import Image,ImageDraw,ImageFont
from rb5000_story import (film,root,summary,lines,example,hit,n,ran,errors,wrong,rows,
                          full,low,median,json)
from neutral_atom.rb5000.physics import path

bg="#091525"
ink="#EDF6FA"
muted="#9DB3C9"
cyan="#4FDFC7"
blue="#76AAFF"
gold="#FFBC67"
grid="#233A50"
red="#FF8679"
fps=15
titles=["从原子束到表面码","让原子慢下来","冷却与装载","每个阱只留一颗","把空位补起来",
        "最后一个空位","动态选择纠错区域","三轮表面码校验","从荧光到译码","单原子化验收","三个阶段的实际结果"]
labels=["离线教学仿真","铷原子源  /  二维与三维磁光阱","偏振梯度冷却  /  光镊阵列","单原子化",
        "搬运重排  /  路径回放","搬运重排  /  结果","局部量子门","校验与辅助位读出","光子计数与经典译码","1,000 批独立仿真","未标定的混合物理模型"]
zero=np.load(root/"trials/00000.npz")
demo=np.load(root/"trials"/("%05d.npz"%int(example["batch"])))
s=json.loads(str(zero["stages"]))
e=json.loads(str(demo["stages"]))
cfg=json.loads((root/"manifest.json").read_text("utf8"))["config"]
assert cfg["sites_side"]==110 and cfg["main_side"]==64 and cfg["rounds"]==3
x=np.array([int(r["singles"]) for r in rows])
hist,edges=np.histogram(x,bins=np.arange(4900,6101,40))
@lru_cache(None)
def font(size,bold=False):
    return ImageFont.truetype("C:/Windows/Fonts/msyh"+("bd" if bold else "")+".ttc",size)

def words(d,x,y,t,size,color=ink,bold=False,anchor="lm"):
    d.text((x,y),str(t),font=font(size,bold),fill=color,anchor=anchor)

def dot(d,x,y,r,color):
    d.ellipse((x-r,y-r,x+r,y+r),fill=color)

def lattice(mask):
    im=Image.new("RGB",(440,440),bg)
    d=ImageDraw.Draw(im)
    for k in np.flatnonzero(mask):
        y,x=divmod(int(k),110)
        d.rectangle((x*4+1,y*4+1,x*4+2,y*4+2),fill=cyan if mask[k]==1 else gold)
    return im

single=lattice(zero["single"])
loaded=lattice(zero["load"])
final=lattice(zero["ids"]>=0)
# Rebuild intermediate masks, including end-of-pass background losses.
def sweep_frames():
    mask=zero["single"].copy()
    frames=[]
    for k,(turn,a,b,_,ok) in enumerate(zero["moves"]):
        if k%40==0:
            frames.append((lattice(mask),a,b))
        mask[a]=False
        mask[b]=ok
        if k+1==len(zero["moves"]) or zero["moves"][k+1,0]!=turn:
            lost=zero["deaths"]
            mask[lost[lost[:,0]==turn,1]]=False
    assert np.array_equal(mask,zero["ids"]>=0)
    return frames
sweeps=sweep_frames()

def chart(j,p):
    im=Image.new("RGB",(1280,720),bg)
    d=ImageDraw.Draw(im)
    words(d,65,48,"Rb   /   87     +     原子阵列实验室",20,cyan,True)
    words(d,1210,48,"%02d   /   11"%(j+1),20,muted,False,"rm")
    d.line((64,82,1216,82),grid,2)
    words(d,65,147,titles[j],46,ink,True)
    words(d,65,210,labels[j],22,muted)
    def metric(y,a,b,col=cyan):
        words(d,65,y,a,23,muted)
        words(d,590,y,b,31,col,True,"rm")
    def box():
        d.rectangle((827,218,1085,476),outline=gold,width=2)
    if j<=5:
        if j==0:
            metric(300,"目标单原子数","5,000")
            metric(385,"固定主阵列","64 × 64")
            metric(470,"独立批次",f"{n:,}")
            metric(555,"验收时点","单原子化后",gold)
            im.paste(single,(736,127))
            box()
        if j==1:
            for k,label in enumerate(["入射原子","二维阱输出","三维阱捕获"]):
                metric(300+k*105,label,f'{s[k]["count"]:,}',[blue,cyan,gold][k])
                d.rounded_rectangle((66,334+k*105,66+int(510*s[k]["count"]/s[0]["count"]),344+k*105),5,fill=[blue,cyan,gold][k])
            rand=np.random.default_rng(15)
            for a,b in rand.normal(size=(580,2)):
                t=(p*1.5+abs(a))%1
                u=700+360*t
                v=352+70*b*(1-t*.88)
                if 160<v<555:
                    dot(d,u,v,2,blue if t<.5 else cyan)
                dot(d,1093+29*a,352+30*b,2,gold)
            words(d,951,560,"原子束示意    /    批次 0000",20,muted,False,"mm")
        if j==2:
            metric(310,"温度变化","170 → 25.2 μK")
            metric(395,"光镊总数","12,100")
            metric(480,"装入原子数",f'{s[4]["count"]:,}',gold)
            metric(555,"源端功率预算","96.81 W")
            im.paste(loaded,(736,127))
        if j==3:
            metric(305,"多占据位点",f'{s[4]["multi"]:,}',gold)
            metric(385,"成对清除原子数",f'{s[5]["pair_loss"]:,}',gold)
            metric(465,"额外损失",s[5]["residual_loss"],red)
            metric(545,"单原子数",f'{s[5]["count"]:,}')
            im.paste(loaded,(736,127))
            w=int(440*min(1,max(0,2*p-.35)))
            im.paste(single.crop((0,0,w,440)),(736,127))
            if 0<w<440:
                d.line((736+w,127,736+w,567),ink,2)
        if j==4:
            layer,a,b=sweeps[min(int(p*len(sweeps)),len(sweeps)-1)]
            metric(315,"主阵列目标","4,096")
            metric(405,"搬运总次数",f'{len(zero["moves"]):,}')
            metric(495,"初排与补位","1 + 2 轮")
            words(d,65,565,"按顺序每 40 次取样，黄色折线为路径",19,muted)
            im.paste(layer,(736,127))
            box()
            pts=[(738+int(4*x),129+int(4*y)) for y,x in path(a,b,110)]
            d.line(pts,gold,3)
            dot(d,*pts[-1],5,ink)
        if j==5:
            for k,(a,b) in enumerate([("单原子化后","singles"),("主阵列","main"),("储备区","reserve")]):
                metric(290+k*80,a,f'{int(rows[0][b]):,}')
            metric(530,"搬运与背景损失",int(rows[0]["background"])+int(rows[0]["transport_loss"]),red)
            im.paste(final,(736,127))
            box()
            for y,x in np.argwhere((zero["ids"].reshape(110,110)<0)[23:87,23:87])+23:
                u,v=738+4*int(x),129+4*int(y)
                r=12+6*math.sin(p*25)
                d.ellipse((u-r,v-r,u+r,v+r),outline=red,width=3)
    if j in (6,7):
        patch=demo["mapping"]
        aux=set(demo["measured_qubits"][:8])
        sites={int(a):int(b) for a,b,_ in patch}
        origin=sites[10]
        def xy(k):
            return 940+(k%110-origin%110)*70,350+(k//110-origin//110)*70
        for a in range(-3,4):
            for b in range(-3,4):
                site=origin+a*110+b
                dot(d,*xy(site),6,grid if demo["ids"][site]>=0 else red)
        for a in sites.values():
            for b in sites.values():
                if abs(a-b) in (1,110):
                    d.line([xy(a),xy(b)],"#40687F",3)
        active=int(p*3)%3
        for q,k in sites.items():
            u,v=xy(k)
            dot(d,u,v,21 if q in aux and j==7 else 17,gold if q in aux else cyan)
            words(d,u,v,"A" if q in aux else "D",16,bg,True,"mm")
        if j==6:
            metric(310,"批号",example["batch"])
            metric(390,"选中候选序号",int(example["rank"])+1)
            metric(470,"数据位  D","9")
            metric(550,"辅助位  A","8",gold)
        else:
            metric(295,"码距","3")
            metric(370,"双比特门噪声",f'{e[7]["p2"]:.2%}')
            for k in range(3):
                words(d,65,445+48*k,f"第 {k+1} 轮",20,ink if k==active else muted)
                for a,bit in enumerate(demo["observed"][8*k:8*k+8]):
                    dot(d,214+a*49,445+48*k,12,gold if bit else grid)
    if j==8:
        metric(300,"判读阈值","8 个光子",gold)
        metric(380,"检测事件",e[-1]["events"])
        metric(460,"原始逻辑读数",int(e[-1]["raw"]))
        metric(540,"译码后逻辑读数",int(e[-1]["logical_error"]))
        for k,count in enumerate(demo["photons"]):
            h=int(count*10*min(1,p*5))
            left=669+k*16
            d.rectangle((left,530-h,left+10,530),fill=cyan if count>=8 else blue)
        d.line((660,450,1200,450),gold,2)
        words(d,935,565,"24 次辅助位读出     +     9 次数据位读出",20,muted,False,"mm")
    if j==9:
        metric(295,"达标批次",f"{hit:,} / {n:,}")
        metric(375,"最低值",f"{int(low):,}")
        metric(455,"中位数",f"{int(median):,}")
        metric(535,"门槛","5,000",gold)
        for k,f in enumerate(hist):
            h=int(f*295/hist.max()*min(1,p*4))
            d.rectangle((656+18*k,526-h,671+18*k,526),fill=cyan)
        d.line((701,200,701,526),gold,3)
        words(d,701,550,"5,000",18,gold,False,"mm")
        words(d,1151,550,"6,000",18,muted,False,"mm")
        words(d,926,165,"每组宽 40 颗    /    高度代表批数",20,muted,False,"mm")
    if j==10:
        for k,(label,count,total,color) in enumerate([
            ("单原子化达标",hit,n,cyan),("主阵列填满",full,n,blue),("局部译码正确",ran-errors,ran,gold)]):
            y=295+k*105
            words(d,65,y,label,26,ink,True)
            d.rounded_rectangle((355,y-10,919,y+10),8,fill=grid)
            d.rounded_rectangle((355,y-10,355+int(564*count/total*min(1,p*4)),y+10),8,fill=color)
            words(d,1210,y,f"{count:,} / {total:,}",30,color,True,"rm")
        words(d,65,581,f"主阵列未满 {n-full} 批       荧光误判 {wrong} 次       逻辑错误 {errors} 批",21,muted)
    d.line((65,620,1215,620),grid,2)
    d.line((65,620,65+int(1150*(j+p)/11),620),cyan,3)
    return im


def stamp(t):
    ms=round(1000*t)
    return "00:%02d:%02d,%03d"%(ms//60000,ms//1000%60,ms%1000)


def main():
    stop=[]
    subs=[]
    audio=bytearray()
    for i,line in enumerate(lines):
        with wave.open(str(film/f"{i}.wav")) as f:
            rate=f.getframerate()
            assert f.getnchannels()==1 and f.getsampwidth()==2
            start=len(audio)/(2*rate)
            audio.extend(f.readframes(f.getnframes()))
            audio.extend(bytes(int(.36*rate)*2))
            end=len(audio)/(2*rate)
            stop.append(round(end*fps))
            subs.append(f"{i+1}\n{stamp(start)} --> {stamp(end)}\n{line}\n")
    with wave.open(str(film/"voice.wav"),"wb") as f:
        f.setparams((1,2,rate,0,"NONE","NONE"))
        f.writeframes(audio)
    (film/"rb5000.srt").write_text("\n".join(subs),encoding="utf8")
    proc=subprocess.Popen(["ffmpeg","-loglevel","error","-y","-f","rawvideo","-pix_fmt","rgb24",
        "-s","1280x720","-r",str(fps),"-i","-","-i",str(film/"voice.wav"),"-c:v","libx264",
        "-preset","veryfast","-crf","17","-pix_fmt","yuv420p","-c:a","aac","-b:a","128k",
        "-movflags","+faststart",str(film/"Rb87-5000.mp4")],stdin=subprocess.PIPE)
    start=0
    for j in range(11):
        end=stop[j*2+1]
        stills={}
        for t in range(start,end):
            tick=0 if j in (0,2,6) else t-start
            if j in (8,9,10):
                tick=min(tick,math.ceil((end-start)/4))
            if tick not in stills:
                stills.clear()
                stills[tick]=chart(j,tick/(end-start))
            im=stills[tick].copy()
            line=lines[j*2+(t>=stop[j*2])]
            words(ImageDraw.Draw(im),640,666,line,min(28,1120//len(line)),ink,True,"mm")
            if t==start+(end-start)*3//4:
                im.save(film/f"frame{j:02}.png")
            proc.stdin.write(im.tobytes())
        start=end
    proc.stdin.close()
    if proc.wait():
        raise RuntimeError("encoding failed")


if __name__=="__main__":
    main()
