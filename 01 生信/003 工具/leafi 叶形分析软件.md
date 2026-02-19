

# 软件链接
[Adam Runions / LeafInterrogator_Zhang_et_al · GitLab](https://gitlab.mpcdf.mpg.de/g-adamrunions/leafinterrogator_zhang_et_al)

为了获得叶子轮廓并量化叶子形状，收集了 3 周龄植物的第一对叶子，压平在透明胶纸上，然后扫描以获得图像。使用叶子询问器 （LeafI） 分析叶子轮廓，这是一个基于 GUI 的系统，为叶子形状分析提供了集成管道。LeafI 在 Python3.5 中实现


1.轮廓提取：使用OpenCV（V.3.2.0.7）进行轮廓提取的图像处理。使用二进制阈值将叶子与图像背景分开，并为每片叶子提取矢量轮廓（例如，一系列 2D 位置）。

- 2.
    
    轮廓加工：编辑轮廓以删除叶柄并指定 2 个共同标志（叶片的尖端和基部）。通过确定叶柄开始变宽的点，手动确定叶柄分离点。对叶片等高线进行重新采样，在连接两个地标的等高线间隔上获得 60 个点（半地标），每个等值线产生 122 个点（左边距 60 点，右边距 60 点，2 个地标）。使用轮廓的弧长采样放置 60 个点（即，将采样点放置在沿每个轮廓间隔的等距点处）。
    
- 3.
    
    简单的形状测量：重新采样的轮廓用于计算每个叶片的面积和狭窄度指数。窄度指数（也称为_伸长率_）是根据围住轮廓的最小面积矩形计算的，方法是采用矩形尺寸的比率：
    

面积和窄度指数从 LeafI 导出为 csv 文件，并绘制在 R 中。LeafI 中的面积以像素为单位报告2并转换为厘米2基于图像尺寸。

- 4.
    
    形状空间分析和可视化：形状空间可视化了叶片形状的对称变化（[图1](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#fig1)F、[2](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#fig2)N、[3](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#fig3)Q、[S3](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#mmc1)S和[S4](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#mmc1)E），是通过对重新采样的叶片轮廓进行椭圆傅里叶描述符（EFD）分析获得的[[49](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#bib44)].使用对称变化消除了由混杂因素引起的不对称变化，包括：环境和发育噪声（即波动的不对称性[[50](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#bib45)]）、[叶型特征](https://www.sciencedirect.com/topics/agricultural-and-biological-sciences/phyllotaxis "Learn more about phyllotaxy from ScienceDirect's AI-generated Topic Pages")的[手性](https://www.sciencedirect.com/topics/biochemistry-genetics-and-molecular-biology/chirality "Learn more about chirality from ScienceDirect's AI-generated Topic Pages")[[51](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#bib46)]以及模糊叶片整体形状的可变表型（例如，_yuc126_、_yuc1246_突变体）。归一化EFD用于该分析，因为它们提供了叶子轮廓的平移、旋转和比例不变表示。在计算EFD之前，通过旋转轮廓将地标（叶尖和叶基部）与y轴对齐来获得旋转不变系数[[52](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#bib47)]。如Kuhl和Giardina[[49](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#bib44)]所述计算平移和尺度不变EFD。对傅里叶系数的前 64 个谐波进行主成分分析。为了分析叶片形状的对称性，在进行[PCA](https://www.sciencedirect.com/topics/biochemistry-genetics-and-molecular-biology/principal-component-analysis "Learn more about PCA from ScienceDirect's AI-generated Topic Pages")之前，将捕获叶片主轴（即连接叶尖和基部的线）的不对称变化的傅里叶系数设置为零[[52](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#bib47)]。[图 1](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#fig1)F、[2](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#fig2)N、[3](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#fig3)Q、[S3](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#mmc1)S 和 [S4](https://www.sciencedirect.com/science/article/pii/S0960982220313683?via%3Dihub=#mmc1)E 中的图是使用 Matplotlib 库 （V 2.0） 创建的，并绘制了前两个主成分的 PCA 值。在所有情况下，前两个分量占方差的 94% 以上，表明它们捕获了叶片的大部分对称形状变化。椭圆表示每组平均值的一半标准差，根据该组协方差矩阵的特征分解计算得出。



# 安装软件

```
pip install virtualenv
```

### linux进入软件
```
python3 -m venv leafiEnv
```
### 激活环境
```
source leafiEnv/bin/activate
```

### Windows进入软件
```
C:\Windows\System32\leafiEnv\Scripts\Activate.ps1
```
### 激活软件
```
.\leafiEnv\Scripts\Activate.ps1
```

### 升级pip包

```
pip3 install --upgrade pip
```

### 配置环境
```
python3 -m pip install -r minimal_requirements.txt
```

### 设置镜像
```
python3 -m pip install -r minimal_requirements.txt -i https://pypi.tuna.tsinghua.edu.cn/simple/
```

### 若安包失败，则手动安装
```
# 如果某些包安装失败，手动安装
python3 -m pip install freetype-py
python3 -m pip install imutils
python3 -m pip install mahotas
python3 -m pip install matplotlib
python3 -m pip install networkx
python3 -m pip install numpy
python3 -m pip install pandas
python3 -m pip install Pillow
python3 -m pip install PyQt5
python3 -m pip install PyOpenGL
python3 -m pip install pyrr
python3 -m pip install QtAwesome
python3 -m pip install scikit-learn
python3 -m pip install scipy


```


### # OpenCV需要特定版本
```
# OpenCV需要特定版本
python3 -m pip install opencv-python==3.4.9.31
```



### 预处理PS更换底色
https://mp.weixin.qq.com/s/pY2ZodcCYmmKkTDW67e7wA



### 启动软件
```
python3 main.py
```

## 路径
```
D:\leafi\leafinterrogator_zhang_et_al-master\LeafInterrogator\leafi
```



### 激活环境
```
leafiEnv\Scripts\activate
```

# WSL（linux系统）
### 路径
```
cd /mnt/d/leafi/leafinterrogator_zhang_et_al-master/LeafInterrogator/leafi
```
### 创建环境
```
python3 -m venv leafiEnv_linux
```
### 激活环境
```
source leafiEnv_linux/bin/activate
```

```
D:\\leafinterrogator_zhang_et_al-master\LeafInterrogator\leafi
```



![[Pasted image 20251112192242.png]]