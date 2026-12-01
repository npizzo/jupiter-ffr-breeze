"""Create a quality-based web overview from the full401-frame render, on Unity."""
from pathlib import Path
import sys,subprocess,json,hashlib,imageio_ffmpeg
source=Path(sys.argv[1]);dest=Path(sys.argv[2]);dest.mkdir(parents=True,exist_ok=False)
ff=imageio_ffmpeg.get_ffmpeg_exe();movie=dest/'fg-evolution.mp4'
# Retain frames0,4,...400: t0,100,...10000. Preserve original timestamps and fixed scales.
subprocess.run([ff,'-v','error','-y','-i',str(source),'-vf','select=not(mod(n\\,4)),setpts=N/(6*TB),scale=720:-2','-r','6','-c:v','libx264','-preset','slow','-crf','28','-pix_fmt','yuv420p','-movflags','+faststart','-an',str(movie)],check=True)
count,seconds=imageio_ffmpeg.count_frames_and_secs(str(movie));assert count==101
subprocess.run([ff,'-v','error','-i',str(movie),'-f','null','-'],check=True)
for label,frame in [('start',0),('middle',50),('end',100)]:
 subprocess.run([ff,'-v','error','-y','-i',str(movie),'-vf',f'select=eq(n\\,{frame})','-frames:v','1',str(dest/(label+'.png'))],check=True)
d=dict(file=movie.name,frames=count,seconds=seconds,width=720,height=590,crf=28,full_decode_pass=True,bytes=movie.stat().st_size,sha256=hashlib.sha256(movie.read_bytes()).hexdigest(),frame_interval_initial_turnover_times=100,source_frames=401,source_frame_interval=25,note='Web overview samples unchanged rendered frames every100 initial turnover times; fixed shared scales and original timestamps. Full401-frame movie and all fields remain on Unity.')
(dest/'delivery.json').write_text(json.dumps(d,indent=2));print(json.dumps(d),flush=True)
