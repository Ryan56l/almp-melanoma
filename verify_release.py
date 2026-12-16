# 在解压目录中核对代码及发布元数据，不读取本地研究输入。
from pathlib import Path
import hashlib
root=Path(__file__).resolve().parent
lines=(root/'RELEASE_SHA256.txt').read_text(encoding='utf8').splitlines()
for line in lines:
    expected,name=line.split('  ',1)
    if hashlib.sha256((root/name).read_bytes()).hexdigest()!=expected:
        raise SystemExit('Checksum mismatch: '+name)
print('Verified',len(lines),'release files.')
