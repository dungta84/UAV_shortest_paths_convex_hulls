# Author: Tran Anh Dung (Trần Anh Dũng), IMACS (HCMUT) and IUH, Vietnam; tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
"""Re-encode the title scene of Supplementary Video S1 in three variants and join it with scenes 01-10."""
import os, subprocess, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'DejaVu Sans'})
W, Hh, FPS = 1280, 720, 30
TXT, GREY = '#202124', '#5f6368'
CG1 = 'Convex hulls and exact visibility-graph reduction'
CG2 = 'for Euclidean shortest paths among polygonal obstacles,'
CG3 = 'with an application to UAV flight among buildings'
SCENE = 'Example on a real urban scene: 51 building outlines, inflated by a safety radius r = 3 m'
AUTH = 'Trần Anh Dũng'
AFF = 'IMACS, Ho Chi Minh City University of Technology (HCMUT), VNU-HCM; Industrial University of Ho Chi Minh City (IUH)'
MAIL = 'tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn'

def frame(lines):
    fig = plt.figure(figsize=(W / 100, Hh / 100), dpi=100, facecolor='#ffffff')
    for y, s, fs, bold, col in lines:
        fig.text(0.5, y, s, ha='center', fontsize=fs, fontweight='bold' if bold else 'normal', color=col)
    fig.canvas.draw()
    img = np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy()
    plt.close(fig)
    return img

VARIANTS = {
    'repo': [(0.64, 'Shortest path planning for UAVs in urban environments', 26, True, TXT),
             (0.555, 'by reducing obstacles with convex hulls', 24, False, TXT),
             (0.47, AUTH, 17, False, TXT),
             (0.38, SCENE, 16, False, GREY),
             (0.32, 'Supplementary video S1', 14, False, GREY)],
    'ewc': [(0.72, CG1, 24, True, TXT), (0.655, CG2, 24, True, TXT), (0.59, CG3, 24, True, TXT),
            (0.50, AUTH, 17, False, TXT), (0.455, AFF, 11.5, False, GREY), (0.415, MAIL, 11.5, False, GREY),
            (0.32, SCENE, 16, False, GREY),
            (0.26, 'Engineering with Computers, Online Resource 1 (ESM_1)', 14, False, GREY)],
    'anon': [(0.68, CG1, 24, True, TXT), (0.615, CG2, 24, True, TXT), (0.55, CG3, 24, True, TXT),
             (0.42, SCENE, 16, False, GREY),
             (0.36, 'Supplementary video S1', 14, False, GREY)],
}

def encode_still(img, out, dur=4.0, fi=0.6, fo=0.5):
    tmp = out.replace('.mp4', '.part.mp4')
    vf = 'format=yuv420p,fade=t=in:st=0:d=%g,fade=t=out:st=%g:d=%g' % (fi, dur - fo, fo)
    p = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', '%dx%d' % (W, Hh),
                          '-r', str(FPS), '-i', '-', '-vf', vf, '-c:v', 'libx264', '-crf', '18', '-preset', 'veryfast',
                          '-pix_fmt', 'yuv420p', '-r', str(FPS), tmp], stdin=subprocess.PIPE)
    b = img.tobytes()
    for _ in range(int(round(dur * FPS))):
        p.stdin.write(b)
    p.stdin.close(); assert p.wait() == 0
    os.replace(tmp, out)

if __name__ == '__main__':
    os.makedirs('variants', exist_ok=True)
    for name, lines in VARIANTS.items():
        img = frame(lines)
        plt.imsave('variants/title_%s.png' % name, img)
        encode_still(img, 'scenes/00_%s.mp4' % name)
        lst = 'scenes/list_%s.txt' % name
        open(lst, 'w').write("file '00_%s.mp4'\n" % name + ''.join("file '%02d.mp4'\n" % i for i in range(1, 11)))
        out = 'variants/video_S1_%s.mp4' % name
        subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'concat', '-safe', '0', '-i', lst, '-c', 'copy',
                        '-movflags', '+faststart', out + '.part.mp4'], check=True)
        os.replace(out + '.part.mp4', out)
        print(name, os.path.getsize(out))
