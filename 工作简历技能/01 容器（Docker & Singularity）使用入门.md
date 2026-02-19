# Docker


### 安装
- • **Ubuntu**：
```
sudo apt-get update  
sudo apt-get install docker-ce docker-ce-cli containerd.io
```
    
- • **CentOS**：
```
sudo yum install -y docker  
sudo systemctl start docker  
sudo systemctl enable docker
```
### 验证安装
```
docker --version
```
### 拉取镜像
```
docker pull ubuntu:latest
```
### 列出本地镜像
```
docker images
```
### 运行容器
```
docker run -it --name my_ubuntu ubuntu:latest /bin/bash
```
### 列出正在运行的容器
```
docker ps
```
### 查看所有容器
```
docker ps -a
```
### 停止运行容器
```
docker stop my_ubuntu
```
### 删除容器
```
docker rm my_ubuntu
```
### 删除本地镜像
```
docker rmi ubuntu:latest
```
### Dockerfile介绍
```
# 使用官方Ubuntu镜像作为基础  
FROM ubuntu:latest  
  
# 更新包列表并安装常用软件  
RUN apt-get update && apt-get install -y \  
    python3 \  
    python3-pip \  
    && rm -rf /var/lib/apt/lists/*  
  
# 设置工作目录  
WORKDIR /app  
  
# 复制当前目录下的文件到容器的/app目录  
COPY . /app  
  
# 安装Python依赖  
RUN pip3 install --no-cache-dir -r requirements.txt  
  
# 暴露端口  
EXPOSE5000

# 设置容器启动时执行的命令  
CMD ["python3", "app.py"]
```
### 构建镜像
```
docker build -t my_python_app .
```
- • `-t`：指定镜像名称及标签。
    
- • `.`：指定Dockerfile所在的路径。
### 构建完成容器之后，运行容器
```
docker run -d -p 5000:5000 --name my_running_app my_python_app
```
# Singularity
![[Pasted image 20251030174139.png]]
### 软件地址
[https://depot.galaxyproject.org/singularity/](https://depot.galaxyproject.org/singularity/)

### 安装
源码安装
```
$ wget https://dl.google.com/go/go1.20.1.linux-amd64.tar.gz
$ tar xf go1.20.1.linux-amd64.tar.gz
$ mv go/* /opt/go/1.20.1

# 设置环境变量
$ export PATH="/opt/go/1.20.1/bin/:$PATH"

$ wget https://github.com/libfuse/libfuse/releases/download/fuse-3.3.0/fuse-3.3.0.tar.xz
$ tar xf fuse-3.3.0.tar.xz
$ cd fuse-3.3.0/
$ mkdir build; cd build
$ module load meson/0.61.5 ninja/1.10.1
$ meson setup --prefix=/opt/fuse/3.3.0 ..
$ ninja
$ ninja install

# 设置环境变量
$ export PKG_CONFIG_PATH="/opt/fuse/3.3.0/lib/pkgconfig:$PKG_CONFIG_PATH"

$ wget https://github.com/plougher/squashfs-tools/archive/refs/tags/4.6.1.tar.gz
$ mv 4.6.1.tar.gz squashfs-tools-4.6.1.tar.gz
$ tar xf squashfs-tools-4.6.1.tar.gz
$ cd  squashfs-tools-4.6.1/squashfs-tools/
# 修改安装位置
# 将Makefile文件中的 INSTALL_PREFIX = /usr/local 改为 INSTALL_PREFIX = /opt/squashfs-tools/4.6.1/
$ make && make install


$ module load glib/2.40.2
$ export VERSION=4.1.2
$ wget https://github.com/sylabs/singularity/releases/download/v${VERSION}/singularity-ce-${VERSION}.tar.gz
$ tar xf singularity-ce-4.1.2.tar.gz
$ cd singularity-ce-4.1.2/
$ ./mconfig --prefix=/opt/singularity/4.1.2/
$ make -C builddir
$ sudo make install -C builddir

# 更改 /opt/singularity/4.1.2/etc/singularity/singularity.conf 文件
# 将 mksquashfs path = /usr/sbin/mksquashfs 更改为 mksquashfs path = /opt/bio/software/squashfs-tools/4.6.1/bin/
```
yym+rpm
```
yum install -y autoconf automake cryptsetup fuse3-devel git glib2-devel libseccomp-devel libtool runc wget zlib-devel

# centos7 yum 安装的squashfs-tools版本低于4.5，singularity 4.1要求squashfs-tools 版本不低于4.5，因此选择从源码编译安装
$ wget https://github.com/plougher/squashfs-tools/archive/refs/tags/4.6.1.tar.gz
$ mv 4.6.1.tar.gz squashfs-tools-4.6.1.tar.gz
$ tar xf squashfs-tools-4.6.1.tar.gz
$ cd  squashfs-tools-4.6.1/squashfs-tools/
$ make && make install
```
### 拉取镜像
```
singularity pull docker://ubuntu:latest
```
### 创建沙盒
```
singularity build --sandbox ubuntu ubuntu.sif
```
### 进入shell，如果不是root用户，需要添加--fakeroot选项
```
singularity shell --writable --fakeroot ubuntu
```
### 安装软件
```
Singularity> apt update  
apt install -y bwa  
apt install -y samtools  
apt install -y bcftools
```
### 保存镜像
```
singularity build --fakeroot bio.sif ubuntu
```
### 运行容器
```
#软件调用
singularity exec bio.sif 
```
```
singularity exec bio.sif bwa index ref.fna
```
### 运行容器
```
singularity run ubuntu_latest.sif

```
### 进入容器交互
```
singularity shell ubuntu_latest.sif
```
### 查看容器信息
```
singularity inspect ubuntu_latest.sif
```
# Docker转化Singularity容器
## 方法一
### 查找镜像ID
```
在运行Docker的主机上，使用`docker images`命令查找所需的Docker镜像ID。
```
### 创建Docker镜像的tarball文件
```
docker save <IMAGE_ID> -o <IMAGE_NAME>.tar
```
### 拷贝tarball文件
```
使用`scp`或其他文件传输工具将tarball文件拷贝到运行Singularity的主机上。
```
### 将tarball转换为Singularity镜像
```
singularity build --sandbox <SINGULARITY_IMAGE_NAME> docker-archive://<PATH_TO_TARBALL>
```
### 运行Singularity沙箱镜像
```
使用`singularity shell`或`singularity exec`命令进入Singularity容器并执行命令。
```
## 方法二
### 从Docker Hub下载【使用`singularity build`命令从Docker Hub下载并构建Singularity镜像。】
```
singularity build <SINGULARITY_IMAGE_NAME>.sif docker://godlovedc/lolcow
```
###  **从Quay下载**：【可以从Quay或其他Docker托管存储库下载并构建Singularity镜像】
```
singularity build <SINGULARITY_IMAGE_NAME>.sif docker://quay.io/biocontainers/samtools:1.17--hd87286a_1
```

### 编写Dockefile
```
编写一个Dockerfile，定义所需的基础镜像和命令。
```
### 使用Dockerfiles
```
singularity build --oci <SINGULARITY_IMAGE_NAME>.oci.sif <Dockerfile>
```
### 构建Singularity镜像
```
• 使用`singularity run`命令运行构建的Singularity镜像。
```

# Docker与Singularity比较


### 设计目标

- • **Docker**：最初设计用于开发、测试和部署微服务，强调快速部署和资源隔离。Docker广泛应用于企业级应用和开发测试环境。
    
- • **Singularity**：专为高性能计算（HPC）和科学计算设计，强调在无root权限环境下的安全性和可移植性。Singularity广泛应用于HPC中心和大规模计算工作流程。
    

### 安全性

- • **Docker**：默认以root用户运行容器，存在一定的安全风险。虽然可以通过用户命名空间等技术提高安全性，但配置较为复杂。
    
- • **Singularity**：默认以非root用户运行容器，避免了root权限带来的安全问题。它提供了更强的安全保障，适合在多用户HPC环境中使用。
    

### 资源管理

- • **Docker**：在资源管理方面较为灵活，但需要用户手动配置资源限制，如内存和CPU的使用。
    
- • **Singularity**：在资源管理方面更加简单直观，支持自动化的资源分配和管理，适合大规模计算任务。
    

### 可移植性

- • **Docker**：Docker镜像可以在不同的操作系统和平台上运行，但在HPC环境中可能会遇到兼容性问题。
    
- • **Singularity**：Singularity容器具有更高的可移植性，能够在不同的HPC系统和云平台上无缝运行。
    

### 使用场景

- • **Docker**：适合微服务架构、持续集成和持续交付（CI/CD）、跨平台部署等场景。
    
- • **Singularity**：适合高性能计算（HPC）、科学计算、大规模数据分析和需要高效利用资源的场

![[Pasted image 20251030174516.png]]