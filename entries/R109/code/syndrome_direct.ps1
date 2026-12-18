# Independent exhaustive enumeration. PowerShell 7 on .NET, no Python calls.
$ErrorActionPreference="Stop"
Add-Type -TypeDefinition @'
using System;
using System.Collections.Generic;
using System.Linq;
public sealed class Exhaust94 {
  bool[] seen;
  int[][] letters;
  long total;
  void Check(int site,int left,int syn){
    if(left!=6 && syn==0)throw new Exception("undetected error");
    seen[syn]=true;
    ++total;
    if(left==0)return;
    for(int i=site;i<letters.Length;i++)
      foreach(int x in letters[i])Check(i+1,left-1,syn^x);
  }
  public string Compute(string rows,int r,int[] missing,int[] planeLabels){
    letters=rows.Split('/').Select(w=>{
        int[] a=w.Split(',').Select(int.Parse).ToArray();
        return a[1]==0?new int[]{a[0]}:new int[]{a[0],a[1],a[0]^a[1]};
    }).ToArray();
    total=0;seen=new bool[1<<r];Check(0,6,0);
    var H=new HashSet<int>(missing);
    for(int i=0;i<seen.Length;i++)if(seen[i]==H.Contains(i))throw new Exception("hole list");
    var flag=new HashSet<string>();
    long edges=0;
    int stopped=0,remaining=0;
    foreach(int w in H){
      // Quotient by w. A new hole is a disjoint missed coset of size two.
      var next=new List<int>();
      foreach(int v in H)if(!seen[v^w] && v<(v^w))next.Add(v);
      if(next.Count==0){stopped++;continue;}
      remaining++;
      foreach(int v in next){
        int[] a={w,v,v^w};
        Array.Sort(a);flag.Add(string.Join(",",a));edges++;
        // Try all lifts of a third kernel direction.
        foreach(int x in next)if(v!=x && !seen[v^x] && !seen[v^w^x])throw new Exception("three-space");
      }
    }
    if(planeLabels.Length!=edges || flag.Count*3!=edges)throw new Exception("size");
    for(int i=0;i<planeLabels.Length;i+=3)
       if(!flag.Remove(string.Join(",",planeLabels.Skip(i).Take(3))))throw new Exception("flag");
    return letters.Length+" "+r+" "+total+" "+H.Count+" "+stopped+" "+remaining+" "+edges+" "+edges/3;
  }
}
'@
$seeds=Get-Content -LiteralPath (Join-Path $PSScriptRoot 'syndrome_kernels.json') -Raw -Encoding utf8 | ConvertFrom-Json
$result=foreach ($a in $seeds){
    $rows=($a.columns | ForEach-Object {$_ -join ','}) -join '/'
    [int[]]$planes=@($a.plane_list | ForEach-Object {$_})
    ([Exhaust94]::new()).Compute($rows,$a.r,([int[]]$a.missing),$planes)
}
[IO.File]::WriteAllText((Join-Path $PSScriptRoot 'syndrome_direct.txt'),($result -join "`n")+"`n",[Text.UTF8Encoding]::new($false))
$result
