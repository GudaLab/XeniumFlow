#!/usr/bin/env python3
"""Bounded Xenium JPEG-2000 TIFF pyramid decoding using Pillow and stdlib."""
import argparse
import io
import json
import math
import struct
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from PIL import Image

SIZES = {1:1, 2:1, 3:2, 4:4, 5:8, 6:1, 7:1, 8:2, 9:4, 10:8, 11:4, 12:8, 13:4, 16:8, 17:8, 18:8}
FORMATS = {1:'B', 3:'H', 4:'I', 6:'b', 8:'h', 9:'i', 11:'f', 12:'d', 13:'I', 16:'Q', 17:'q', 18:'Q'}

def read_ifds(handle):
    endian = {'II':'<', 'MM':'>'}[handle.read(2).decode()]
    version, = struct.unpack(endian+'H', handle.read(2))
    if version == 43:
        width, zero = struct.unpack(endian+'HH', handle.read(4))
        if width != 8 or zero != 0:
            raise ValueError('Unsupported BigTIFF header')
        count_fmt, offset_fmt, entry_size, inline = 'Q', 'Q', 20, 8
    elif version == 42:
        count_fmt, offset_fmt, entry_size, inline = 'H', 'I', 12, 4
    else:
        raise ValueError('Not a TIFF file')
    first, = struct.unpack(endian+offset_fmt, handle.read(inline))
    queue, visited, pages = [first], set(), []
    while queue:
        offset = queue.pop(0)
        if not offset or offset in visited:
            continue
        visited.add(offset)
        if len(visited) > 4096:
            raise ValueError('Too many TIFF directories')
        handle.seek(offset)
        n, = struct.unpack(endian+count_fmt, handle.read(struct.calcsize(count_fmt)))
        if n > 10000:
            raise ValueError('Invalid TIFF directory')
        entries = [handle.read(entry_size) for _ in range(n)]
        nxt, = struct.unpack(endian+offset_fmt, handle.read(inline))
        tags = {}
        for entry in entries:
            tag, typ, count = struct.unpack(endian+('HHQ' if version == 43 else 'HHI'), entry[:-inline])
            size = SIZES.get(typ, 0)*count
            if not size or size > 64*1024**2:
                continue
            value = entry[-inline:]
            if size > inline:
                ptr, = struct.unpack(endian+offset_fmt, value)
                handle.seek(ptr)
                value = handle.read(size)
            else:
                value = value[:size]
            if typ == 2:
                tags[tag] = value.rstrip(bytes([0])).decode('utf-8', errors='replace')
            elif typ in FORMATS:
                tags[tag] = list(struct.unpack(endian+str(count)+FORMATS[typ], value))
        pages.append(tags)
        queue.extend(tags.get(330, []))
        if nxt:
            queue.append(nxt)
    return pages

def make_preview(source, output, metadata, max_dim=1600, channel=0, roi=None):
    with open(source, 'rb') as handle:
        pages = read_ifds(handle)
        candidates = [p for p in pages if 256 in p and 257 in p and 324 in p]
        if not candidates:
            raise ValueError('No tiled image pyramid found; use a TIFF/PNG preview')
        full = max(candidates, key=lambda p:p[256][0]*p[257][0])
        full_w, full_h = full[256][0], full[257][0]
        region = roi if roi is not None else (0,0,full_w,full_h)
        x0,y0,x1,y1 = region
        x0,y0,x1,y1 = max(0,x0),max(0,y0),min(full_w,x1),min(full_h,y1)
        if x0>=x1 or y0>=y1:
            raise ValueError('ROI does not intersect the image')
        levels = {}
        for p in candidates:
            dims = (p[256][0], p[257][0])
            if abs(dims[0]/dims[1]-full_w/full_h) < 0.02:
                levels.setdefault(dims, []).append(p)
        large = [d for d in levels if max((x1-x0)*d[0]/full_w,(y1-y0)*d[1]/full_h) >= max_dim]
        dims = min(large, key=lambda d:d[0]*d[1]) if large else max(levels, key=lambda d:d[0]*d[1])
        if channel >= len(levels[dims]):
            raise ValueError('Channel not present at this pyramid level')
        page = levels[dims][channel]
        w, h = dims
        left,top = math.floor(x0*w/full_w),math.floor(y0*h/full_h)
        right,bottom = math.ceil(x1*w/full_w),math.ceil(y1*h/full_h)
        if (right-left)*(bottom-top) > 40_000_000:
            raise ValueError('Requested ROI exceeds preview memory limit')
        if page.get(277,[1])[0] != 1:
            raise ValueError('Expected a single-channel morphology image')
        if page.get(259,[0])[0] not in (33003,33004,33005,34712):
            raise ValueError('Expected JPEG-2000 Xenium tiles')
        tw, th = page[322][0], page[323][0]
        if tw*th > 16_000_000:
            raise ValueError('Tile exceeds memory limit')
        canvas = np.zeros((bottom-top,right-left), dtype=np.float32)
        ncol = math.ceil(w/tw)
        expected = ncol*math.ceil(h/th)
        if len(page[324]) != expected or len(page[325]) != expected:
            raise ValueError('Unexpected tile count')
        for idx, (offset,length) in enumerate(zip(page[324],page[325])):
            x, y = idx % ncol*tw, idx // ncol*th
            if x>=right or y>=bottom or x+tw<=left or y+th<=top:
                continue
            if length > 128*1024**2:
                raise ValueError('Compressed tile exceeds size limit')
            handle.seek(offset)
            tile = np.asarray(Image.open(io.BytesIO(handle.read(length))), dtype=np.float32)
            xa,ya,xb,yb = max(x,left),max(y,top),min(x+tw,right),min(y+th,bottom)
            canvas[ya-top:yb-top,xa-left:xb-left] = tile[ya-y:yb-y,xa-x:xb-x]
    positive = canvas[canvas > 0]
    lo, hi = np.percentile(positive,[1,99.5]) if len(positive) else (0,1)
    gray = np.uint8(np.clip((canvas-lo)/max(hi-lo,1),0,1)*255)
    im = Image.fromarray(gray)
    im.thumbnail((max_dim,max_dim),getattr(Image,'Resampling',Image).LANCZOS)
    im.save(output)
    info = dict(source=Path(source).name, source_width=full_w, source_height=full_h,
                original_width=(right-left)*full_w/w, original_height=(bottom-top)*full_h/h,
                crop_x=left*full_w/w, crop_y=top*full_h/h,
                width=im.width, height=im.height, pyramid_width=w, pyramid_height=h,
                channel=channel, contrast_percentiles=[1,99.5], pixel_size_um=None)
    description = next((p[270] for p in pages if 270 in p),'')
    if description:
        root = ET.fromstring(description)
        pixels = next((el for el in root.iter() if el.tag.split('}')[-1]=='Pixels'),None)
        if pixels is not None and 'PhysicalSizeX' in pixels.attrib:
            if pixels.attrib.get('PhysicalSizeXUnit','µm') in ('µm','um','micrometer'):
                info['pixel_size_um'] = float(pixels.attrib['PhysicalSizeX'])
    Path(metadata).write_text(json.dumps(info,indent=2))
    print(json.dumps(info))

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('source'); parser.add_argument('output'); parser.add_argument('metadata')
    parser.add_argument('--max-dim',type=int,default=1600)
    parser.add_argument('--channel',type=int,default=0)
    parser.add_argument('--roi',type=float,nargs=4,help='X0 Y0 X1 Y1 in full-resolution pixels')
    args = parser.parse_args()
    make_preview(args.source,args.output,args.metadata,args.max_dim,args.channel,args.roi)
