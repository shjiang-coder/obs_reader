# 基本使用
```
module load interproscan/5.55-88.0
interproscan.sh -i no_match_100.fa -f tsv -cpu 8
```



# 离线使用
```
$ module load interproscan/5.55-88.0
$ interproscan.sh -i test_single_protein.fasta -f tsv -cpu 20 -dp
```