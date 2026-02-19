#配置
[[配置]]
### 注意环境变量


# 检测安装python pip
```
where.exe pip
```



# 安装pip
```
curl https://bootstrap.pypa.io/get-pip.py -o get-pip.py
python get-pip.py
```


# 更新pip
```
py -m pip install --upgrade pip
```
## 设置永久路径
```powershell
[Environment]::SetEnvironmentVariable(
    "PATH",
    [Environment]::GetEnvironmentVariable("PATH", "Machine") + ";D:\File\software\Scripts",
    "Machine"
)
```
## 刷新PATH路径
```powershell
$env:PATH = [System.Environment]::GetEnvironmentVariable('PATH', 'Machine') + ';' + [System.Environment]::GetEnvironmentVariable('PATH', 'User')
```
## 验证配置
```powershell
pip3 --version
```





# 安装radian
```
py -m pip install -U radian -i https://pypi.tuna.tsinghua.edu.cn/simple
```
# 设置radian环境变量
## 设置永久路径
```powershell
[Environment]::SetEnvironmentVariable(
    "PATH",
    [Environment]::GetEnvironmentVariable("PATH", "Machine") + ";D:\File\software\Scripts",
    "Machine"
)
```
## 刷新PATH路径
```powershell
$env:PATH = [System.Environment]::GetEnvironmentVariable('PATH', 'Machine') + ';' + [System.Environment]::GetEnvironmentVariable('PATH', 'User')
```
## 验证配置
```powershell
radian --version
```
---
## 临时配置环境路径
```bash
$env:PATH += ";D:\File\software\Scripts"
```
## 验证
```bash
radian --version
```
## 配置内核
```r
install.packages("IRkernel")
```
## 申请内核权限
```r
IRkernel::installspec(user = FALSE)  # 管理员权限安装（推荐）
```



# Windows  用户下添加环境变量
```
D:\File\software\Scripts\radian.exe
```
![[Pasted image 20250701073634.png]]

# 设置
![[Pasted image 20250701074104.png]]
![[Pasted image 20250701074152.png]]
![[Pasted image 20250701074534.png]]
![[Pasted image 20250701074547.png]]





# 新建R脚本进行运行
![[Pasted image 20250701074929.png]]



# 安装Jupyter
![[Pasted image 20250701075042.png]]

# 安装
```
pip install jupyter --trusted-host pypi.douban.com
```

![[Pasted image 20250701081320.png]]

# jupyter运行
```
course.df <-read.table("D:\\File\\tmp\\基因.txt",header TRUE,sep ="\t")

head(course.df)#看前面大约1o行的内容

dim(course.df)#看有多少行、多少列

course.df$Exam[1:20]#看前20行的Exam
```