function pts = readOBJPoints(filename)
% 仅支持顶点(v)的OBJ曲线文件
fid = fopen(filename, 'r');
if fid < 0
    error('无法打开OBJ文件：%s', filename);
end
V = [];
while ~feof(fid)
    tline = fgetl(fid);
    if startsWith(tline, 'v ')
        nums = sscanf(tline(3:end), '%f');
        V = [V; nums'];
    end
end
fclose(fid);
pts = V;
end
