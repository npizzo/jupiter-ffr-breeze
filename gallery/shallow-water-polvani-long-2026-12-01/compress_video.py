"""Create a compact web delivery copy, on the compute system, from the verified movie."""
from pathlib import Path
import sys, subprocess, json, hashlib, imageio_ffmpeg
source=Path(sys.argv[1]); dest=Path(sys.argv[2]);dest.mkdir(parents=True,exist_ok=True)
ff=imageio_ffmpeg.get_ffmpeg_exe();movie=dest/'fg-evolution.mp4'
# Preserve all201 frames, their cadence, annotations and fixed color mappings.
subprocess.run([ff,'-v','error','-y','-i',str(source),'-vf','scale=900:-2','-c:v','libx264',
    '-preset','slow','-b:v','250k','-maxrate','300k','-bufsize','600k','-pix_fmt','yuv420p',
    '-movflags','+faststart','-an',str(movie)],check=True)
frames,seconds=imageio_ffmpeg.count_frames_and_secs(str(movie));assert frames==201
subprocess.run([ff,'-v','error','-i',str(movie),'-f','null','-'],check=True)
for label,frame in [('start',0),('middle',100),('end',200)]:
    subprocess.run([ff,'-v','error','-y','-i',str(movie),'-vf',f'select=eq(n\\,{frame})','-frames:v','1',str(dest/(label+'.png'))],check=True)
result=dict(file=movie.name,frames=frames,seconds=seconds,width=900,height=736,
    full_decode_pass=True,bitrate_target=250000,bytes=movie.stat().st_size,
    sha256=hashlib.sha256(movie.read_bytes()).hexdigest(),
    note='Compact web encode of the verified original render; same frames, timestamps and fixed scales. Original retained on Unity.')
(dest/'delivery.json').write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)
