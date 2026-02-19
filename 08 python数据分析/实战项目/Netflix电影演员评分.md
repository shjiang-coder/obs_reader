# 数据评估
### 加载`pandas`包
```
import pandas as pd
```
### 加载表格`titles.csv"` 和`credits.csv`
```
original_titles = pd.read_csv("titles.csv")
original_credits = pd.read_csv("credits.csv")
```
### 查看表格
```
original_titles.head()
original_credits.head()
```

# 评估和清理数据
### 拷贝一份数据
```
cleaned_titles = original_titles.copy()
cleaned_credits = original_credits.copy()
```
### 数据整齐度评估
```
cleaned_titles.head(10)
```
### 转化数据类型
```
#查看信息
cleaned_titles['genres']

#字符串转化至列表
cleaned_titles['genres'] = cleaned_titles['genres'].apply(lambda s: eval(s))
cleaned_titles['genres'][1]
```
### 拆分
```
cleaned_titles = cleaned_titles.explode("genres")
cleaned_titles.head(10)
```
### 干净度统计
```
cleaned_credits.info()
```
### 转化`person_id`演员ID数据类型转化至字符串形式
```
cleaned_credits["person_id"] = cleaned_credits["person_id"].astype("str")
cleaned_credits["person_id"]
```
### 查看缺失值
```
cleaned_titles.query("imdb_score.isnull()")
```
### 删除缺失值
```
cleaned_titles = cleaned_titles.dropna(subset=["imdb_score"])
```
### 再次统计缺失值
```
cleaned_titles["imdb_score"].isnull().sum()
```
### 处理重复值
```
cleaned_credits.duplicated().sum()
```
### 统计不一致信息
```
cleaned_titles['genres'].value_counts()
```
### 删除空字符
```
cleaned_titles = cleaned_titles.query('genres != ""')
cleaned_titles.query('genres == ""')
```
### 查看表格具体统计信息
```
with pd.option_context('display.max_rows', None):
    print(cleaned_titles['production_countries'].value_counts())
```
### 将`"LB"`和`"Lebanon"`统一为`LB`
```
# 对每个观察值"production_countries"列的列表运用上面的函数
cleaned_titles["production_countries"] = cleaned_titles["production_countries"].replace({"Lebanon": "LB"})

# 检查"Lebanon"是否还存在
with pd.option_context('display.max_rows', None):
    print(cleaned_titles.explode('production_countries')['production_countries'].value_counts())
```
### 统计评分高的演员信息
```
genres_max_scores = imdb_score_groupby_genres_and_person_id_df.groupby("genres")["imdb_score"].max()
genres_max_scores
```
### 统计相同流派
```
genres_max_score_with_actor_name = genres_max_score_with_actor_name.sort_values("genres").reset_index().drop("index", axis=1)
genres_max_score_with_actor_name
```