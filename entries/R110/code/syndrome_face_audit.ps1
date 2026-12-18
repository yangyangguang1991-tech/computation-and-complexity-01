$ErrorActionPreference='Stop'
Add-Type -TypeDefinition @'
using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Security.Cryptography;
public sealed class FaceAudit94{
  public static string Run(string rows,string digest){
    if(!BitConverter.IsLittleEndian)throw new Exception("little endian required");
    ulong[][] p=rows.Split('/').Select(x=>x.Split(',').Select(ulong.Parse).ToArray()).ToArray();
    int r=53,n=p.Length;
    var basis=new ulong[r];
    foreach(var c in p)foreach(ulong a in c){
       ulong u=a;
       while(u!=0){
           int b=BitOperations.Log2(u);
           if(basis[b]==0){basis[b]=u;break;}
           u^=basis[b];
       }
    }
    if(basis.Any(x=>x==0))throw new Exception("rank");
    int pairs=0;
    for(int i=0;i<r;i++)for(int j=0;j<i;j++){
       int anti=0;
       foreach(var c in p){
          int a=(int)(((c[0]>>i)&1)+2*((c[1]>>i)&1));
          int b=(int)(((c[0]>>j)&1)+2*((c[1]>>j)&1));
          if(a>0 && b>0 && a!=b)anti++;
       }
       if(anti%2!=0)throw new Exception("commutation");
       pairs++;
    }
    ulong[] singles=p.SelectMany(a=>new ulong[]{a[0],a[1],a[0]^a[1]}).ToArray();
    var data=new List<ulong>{0};
    var face=new HashSet<ulong>();
    for(int i=0;i<singles.Length;i++){
       ulong a=singles[i];
       data.Add(a); if(a<32)face.Add(a);
       for(int j=3*(1+i/3);j<singles.Length;j++){
          ulong b=a^singles[j];
          data.Add(b);if(b<32)face.Add(b);
          for(int k=3*(1+j/3);k<singles.Length;k++)data.Add(b^singles[k]);
       }
    }
    if(face.Count!=16 || face.Any(a=>a<16))throw new Exception("slice");
    var v=data.ToArray();Array.Sort(v);
    for(int k=1;k<v.Length;k++)if(v[k]==v[k-1])throw new Exception("distance");
    string hash=Convert.ToHexString(SHA256.HashData(System.Runtime.InteropServices.MemoryMarshal.AsBytes(v.AsSpan()))).ToLowerInvariant();
    if(hash!=digest)throw new Exception("hash");
    return n+" "+r+" "+pairs+" "+v.Length+" "+face.Count+" "+hash;
  }
}
'@
$inputData=Get-Content -LiteralPath (Join-Path $PSScriptRoot 'syndrome_face.json') -Raw -Encoding utf8 | ConvertFrom-Json
$rows=($inputData.columns | ForEach-Object {$_ -join ','}) -join '/'
$outputLine=[FaceAudit94]::Run($rows,$inputData.sha256)
[IO.File]::WriteAllText((Join-Path $PSScriptRoot 'syndrome_face_audit.txt'),$outputLine+"`n",[Text.UTF8Encoding]::new($false))
$outputLine
