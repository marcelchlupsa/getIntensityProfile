// Lossless NumPy archives with a C-order stack and the original preamble.
using System;
using System.IO;
using System.IO.Compression;
using System.Text;
using System.Security.Cryptography;
using System.Threading.Tasks;
public static class RawScanExport {
    static byte[] Header(string dtype, string shape) {
        string h = "{'descr': '"+dtype+"', 'fortran_order': False, 'shape': ("+shape+"), }";
        h = h.PadRight(((h.Length+11+63)/64)*64-11)+"\n";
        return Encoding.GetEncoding(28591).GetBytes("\u0093NUMPY\u0001\0"+(char)h.Length+"\0"+h);
    }
    static string Digest(Stream s) {
        using (var sha = SHA256.Create())
            return BitConverter.ToString(sha.ComputeHash(s)).Replace("-","").ToLowerInvariant();
    }
    static void Copy(Stream src, Stream dst, long len) {
        byte[] buf = new byte[1024*1024];
        while(len>0) {
            int n = src.Read(buf,0,(int)Math.Min(buf.Length,len));
            if(n==0) throw new EndOfStreamException();
            dst.Write(buf,0,n);
            len-=n;
        }
    }
    static string ConvertOne(string file, string dest) {
        string name = Path.GetFileName(file);
        string path = Path.Combine(dest,name+".npz");
        long size = new FileInfo(file).Length;
        long n = (size-8192)/8388608;
        if((n!=10 && n!=40) || size != 8192+n*8388608) throw new InvalidDataException(name);
        string[] names = {"header.npy","frames.npy"};
        byte[][] headers = {Header("|u1","8192,"),Header("<u2",n+", 2048, 2048")};
        long[] lengths = {8192,size-8192};
        string hash;
        using(var src=File.OpenRead(file)) {
            hash=Digest(src);
            src.Position=0;
            if(!File.Exists(path)) {
                using(var f=File.Open(path+".partial",FileMode.Create,FileAccess.Write))
                using(var zip=new ZipArchive(f,ZipArchiveMode.Create)) {
                    for(int j=0;j<2;j++)
                        using(var dst=zip.CreateEntry(names[j],CompressionLevel.Fastest).Open()) {
                            dst.Write(headers[j],0,headers[j].Length);
                            Copy(src,dst,lengths[j]);
                        }
                }
                File.Move(path+".partial",path);
            }
        }
        using(var f=File.OpenRead(path))
        using(var zip=new ZipArchive(f,ZipArchiveMode.Read))
        using(var sha=SHA256.Create())
        using(var output=new CryptoStream(Stream.Null,sha,CryptoStreamMode.Write)) {
            for(int j=0;j<2;j++)
                using(var s=zip.GetEntry(names[j]).Open()) {
                    foreach(byte b in headers[j]) if(s.ReadByte()!=b) throw new InvalidDataException(name);
                    Copy(s,output,lengths[j]);
                    if(s.ReadByte()!=-1) throw new InvalidDataException(name);
                }
            output.FlushFinalBlock();
            if(BitConverter.ToString(sha.Hash).Replace("-","").ToLowerInvariant()!=hash)
                throw new InvalidDataException("SHA256 mismatch "+name);
        }
        Console.WriteLine("Verified "+name);
        return hash+"  "+name;
    }
    public static void Run(string root) {
        string dest=Path.Combine(root,"npz");
        Directory.CreateDirectory(dest);
        string[] files = Directory.GetFiles(Path.Combine(root,"ge5"),"*.edf.ge5");
        if(files.Length==0) throw new FileNotFoundException("No raw scans");
        Array.Sort(files);
        string[] lines = new string[files.Length];
        Parallel.For(0,files.Length,new ParallelOptions {MaxDegreeOfParallelism=4},
            i => lines[i]=ConvertOne(files[i],dest));
        File.WriteAllLines(Path.Combine(dest,"SHA256SUMS"),lines,Encoding.ASCII);
    }
}
