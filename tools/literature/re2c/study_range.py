"""Read an immutable ZIP directory and requested members by byte range, with a bounded cache."""
import io,urllib.request
class RemoteZip(io.RawIOBase):
    def __init__(self,url):
        self.url=url
        req=urllib.request.Request(url,headers={'Range':'bytes=0-0'})
        with urllib.request.urlopen(req,timeout=180)as r:
            assert r.status==206;self.size=int(r.headers['Content-Range'].split('/')[-1])
            self.tag=r.headers.get('ETag');assert len(r.read())==1
        self.pos=0;self.block=b'';self.at=-1
    def tell(self):return self.pos
    def seekable(self):return True
    def readable(self):return True
    def seek(self,off,whence=0):
        p=off if whence==0 else self.pos+off if whence==1 else self.size+off
        if p<0:raise OSError('invalid seek')
        self.pos=p;return p
    def read(self,n=-1):
        if n<0:n=self.size-self.pos
        stop=min(self.size,self.pos+n);parts=[]
        while self.pos<stop:
            if not self.at<=self.pos<self.at+len(self.block):
                self.at=self.pos;right=min(self.at+(8<<20)-1,self.size-1);req=urllib.request.Request(self.url,headers={'Range':f'bytes={self.at}-{right}'})
                with urllib.request.urlopen(req,timeout=180)as r:
                    assert r.status==206 and r.headers['Content-Range']==f'bytes {self.at}-{right}/{self.size}' and r.headers.get('ETag')==self.tag
                    self.block=r.read();assert len(self.block)==right-self.at+1
            count=min(stop-self.pos,self.at+len(self.block)-self.pos);start=self.pos-self.at;parts.append(self.block[start:start+count]);self.pos+=count
        return b''.join(parts)
