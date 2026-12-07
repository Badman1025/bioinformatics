import numpy as np
import plotly.graph_objects as go
from scipy.ndimage import gaussian_filter
import os

filepath = "MD_Setup/FLNA_estradiol/proj_2d.xvg" 

if not os.path.exists(filepath):
    print(f"❌ 找不到文件 {filepath}，请检查路径。")
else:
    # 2. 读取数据
    data = np.loadtxt(filepath, comments=['#', '@'])
    pc1 = data[:, 0]
    pc2 = data[:, 1]
    
    # 3. 计算自由能 (高斯平滑处理)
    hist, xedges, yedges = np.histogram2d(pc1, pc2, bins=50, density=True)
    free_energy = np.zeros_like(hist)
    valid_bins = hist > 0
    free_energy[valid_bins] = -np.log(hist[valid_bins])
    
    vmax_val = 8.0
    free_energy[~valid_bins] = vmax_val
    free_energy = gaussian_filter(free_energy, sigma=1.0)
    free_energy = np.clip(free_energy, 0, vmax_val)
    
    # 4. 生成网格中心坐标
    x_centers = (xedges[:-1] + xedges[1:]) / 2
    y_centers = (yedges[:-1] + yedges[1:]) / 2
    X, Y = np.meshgrid(x_centers, y_centers)
    Z = free_energy.T 

    # 5. 绘制 3D 表面 + 等高线投影 (修复了 Plotly 语法)
    fig = go.Figure(data=[
        # 第一层：主 3D 表面
        go.Surface(
            z=Z, x=X, y=Y,
            colorscale='Jet',
            cmin=0, cmax=vmax_val,
            # 【修复点】：废弃了 titleside，改用 title=dict(side="right")
            colorbar=dict(title=dict(text='G (kJ/mol)', side='right'), len=0.7),
            name='Energy Surface',
            showscale=True
        ),
        # 第二层：底部等高线投影
        go.Surface(
            z=np.full_like(Z, -0.5), 
            x=X, y=Y,
            surfacecolor=Z,
            colorscale='Jet',
            cmin=0, cmax=vmax_val,
            showscale=False,
            opacity=0.8,
            contours=dict(
                z=dict(show=True, usecolormap=True, highlightcolor="black", project=dict(z=True))
            )
        )
    ])

    # 6. 美化 3D 布局
    fig.update_layout(
        title=dict(
            text='3D Gibbs Free Energy Landscape',
            font=dict(size=22, family='Arial', weight='bold'),
            x=0.5
        ),
        scene=dict(
            xaxis_title='PC1',
            yaxis_title='PC2',
            zaxis_title='G (kJ/mol)',
            xaxis=dict(backgroundcolor="white", gridcolor="lightgrey", showbackground=True),
            yaxis=dict(backgroundcolor="white", gridcolor="lightgrey", showbackground=True),
            zaxis=dict(backgroundcolor="white", gridcolor="lightgrey", showbackground=True),
            camera=dict(eye=dict(x=1.5, y=-1.5, z=1.0))
        ),
        width=1000,
        height=850,
        margin=dict(l=50, r=50, b=50, t=80),
        template='plotly_white'
    )

    # 7. 保存为高清静态图和交互式 HTML
    output_png = "FEL_3D_Advanced.png"
    output_html = "FEL_3D_Interactive.html"
    
    fig.write_image(output_png, scale=2)
    fig.write_html(output_html)
    
    print(f"✅ 成功生成 3D 静态高清图: {os.path.abspath(output_png)}")
    print(f"✅ 成功生成 3D 交互网页: {os.path.abspath(output_html)}")