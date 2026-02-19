


# SQL学习
LeetCode
[力扣 (LeetCode) 全球极客挚爱的技术成长平台](https://leetcode.cn/)

[数据分析补充文档_WX - 飞书云文档](https://iaauzeoabbd.feishu.cn/wiki/Z9UEwBIwgiMzSpkqU7Fc4cWbnjd)

[字节跳动SQL使用手册-1014](https://docs.qq.com/doc/DSUZpanNCekVGZEFi)

[SQL实战手册：从业务问题到查询逻辑的案例驱动式教程（含留存分析/多表联查/窗口函数等核心场景拆解）](https://mp.weixin.qq.com/s/R1dQVGGARMO6JY1XymFLJw)


# python
**Python：** 廖雪峰的Python教程入门足够了。然后直接看《利用Python进行数据分析》这本书（Wes McKinney写的，Pandas的作者），这本书是圣经，反复看，代码敲烂。

# 统计学
**统计学：** 可汗学院的统计学公开课，非常形象易懂。然后看《商务与经济统计》这本书，不用全看，重点理解假设检验、P值、置信区间、回归这几章。






# 进阶和实践阶段：

**项目来源：**

- **Kaggle：** 不是让你去打比赛拿名次的，是去看那些高分大佬的Notebook，学习他们的分析思路、代码技巧和可视化方法。这是免费的顶级教程。
- **天池、DataCastle等国内平台：** 更贴近国内的业务场景，有很多企业发布的真实赛题。
- **关注一些公司的技术博客：** 比如Airbnb、Netflix、Uber、美团、滴滴等，他们会分享很多内部的数据科学和分析案例，这是学习顶尖公司如何应用数据的最好窗口。

  
  面向对象更加正对的是步骤
  面向过程更加面对的是整个对象用途进行编程
  **面向过程是编年体：面向对象是纪传体 **

  封装：提供面向那个对象的方法，提供使用方法

  继承：学生包含小学生和大学生，父类的功能可以重复利用不用再定义

  多态：调用写作业方法，然后根据不同类型调用不同方法

![[Pasted image 20251021154506.png]]
捕捉错误


asserTrue（）


# Jupyter Notebook  
![[Pasted image 20251021165109.png]]
## 安装
```
pip install notebook
```
## 启动
```
Jupyter Notebook
```
## 页面地址
```
http://localhost:8888/?token=a21f2890b01ad40eb8731a3c809291d46fe4ee6a8fea9f80
```

![[Pasted image 20251021165611.png]]

## 关闭
Ctrl + C 要在终端中关闭

## 快捷键
shift键 + 回车 快速运行
a   添加单元格
dd  删除单元格


# Markdown格式
![[Pasted image 20251021170633.png]]

![[Pasted image 20251021170640.png]]

![[Pasted image 20251021170858.png]]

![[Pasted image 20251021170906.png]]

![[Pasted image 20251021171451.png]]

![[Pasted image 20251021171548.png]]

![[Pasted image 20251021171759.png]]

# NumPy
Numerical python

![[Pasted image 20251021172727.png]]

![[Pasted image 20251021172842.png]]
## 返回数字维度
![[Pasted image 20251021172914.png]]

## 返回数据类型
![[Pasted image 20251021172942.png]]

## 创建数组
![[Pasted image 20251021173035.png]]

## 
![[Pasted image 20251021174052.png]]


## 切片
![[Pasted image 20251021174828.png]]

## 相同位置进行加减
![[Pasted image 20251021174909.png]]

## 广播机制
![[Pasted image 20251021174927.png]]

## 符号
![[Pasted image 20251021175030.png]]

## 合并表格
![[Pasted image 20251021175157.png]]


# Pandas
## 切片
![[Pasted image 20251021175949.png]]

## iloc
提取位置索引

## loc
提取标签索引

## 标签索引进行对齐
![[Pasted image 20251021180637.png]]

## 赋予第一个表格
![[Pasted image 20251021180755.png]]

## describe
![[Pasted image 20251021181004.png]]

## 同样广播机制
![[Pasted image 20251021181024.png]]

## 转置
![[Pasted image 20251021182240.png]]

## 替代缺失值
![[Pasted image 20251021183000.png]]

## 删除行
![[Pasted image 20251021183608.png]]

## 删除列
![[Pasted image 20251021183641.png]]

## 运算+ 10
![[Pasted image 20251021183855.png]]

## ser因为是数字类型不能describe需要转化int（整数）
![[Pasted image 20251021184726.png]]

## 数据获取

JOSN格式要求
![[Pasted image 20251021185044.png]]
## 设置索引
```
pd.read_csv("./fin.csv,index_col='player_id')
```

## 查看列表的第几行 
```
pd.set_optin("display.max_colwidth",500)
```

## 查看所有信息
```
df1.info()
```

# 数据清理
结构、内容
标准
![[Pasted image 20251021190209.png]]

![[Pasted image 20251021190303.png]]

![[Pasted image 20251021190313.png]]

![[Pasted image 20251021190322.png]]

![[Pasted image 20251021190328.png]]

评估缺失值NaN
```
df3.info()
```
## 统计空缺值的数量
![[Pasted image 20251021190508.png]]

## 提取空缺值的行
![[Pasted image 20251021190618.png]]

## 重复数值
![[Pasted image 20251021190703.png]]

## 评估不一致数据
![[Pasted image 20251021190724.png]]

## 清理前的数据是宽数据
## 清理后的数据是长数据


![[Pasted image 20251021191509.png]]


![[Pasted image 20251021191527.png]]


![[Pasted image 20251021191557.png]]

![[Pasted image 20251021191611.png]]


## 自动找到缺失值，然后进行填充
![[Pasted image 20251021191724.png]]


## 只删除统计数据那列的缺失值
![[Pasted image 20251021191903.png]]

## 删除重复值
![[Pasted image 20251021191921.png]]

## 删除第二次出现的重复值
![[Pasted image 20251021192010.png]]

## 保留第二次出现、删除前一次出现的重复值
![[Pasted image 20251021192038.png]]

## 替换值
![[Pasted image 20251021192119.png]]

## 数据集获得
![[Pasted image 20251021192535.png]]
