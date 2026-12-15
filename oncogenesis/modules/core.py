"""Shared evidence checks, not clinical decision support."""
from dataclasses import dataclass

@dataclass(frozen=True)
class Evidence:
    source: str
    release: str
    sha256: str
    endpoint: str
    limitations: str
    def __post_init__(self):
        if not all(isinstance(v,str) and v.strip() for v in (self.source,self.release,self.sha256,self.endpoint,self.limitations)):
            raise ValueError("All evidence fields required")
        if len(self.sha256)!=64 or any(c not in "0123456789abcdef" for c in self.sha256):
            raise ValueError("Invalid SHA-256")

def disjoint_groups(train,test):
    a,b=set(train),set(test)
    if not a or not b or None in a or None in b or a&b:
        raise ValueError("Require nonempty disjoint experimental groups")
    return {"train_groups":len(a),"test_groups":len(b)}
