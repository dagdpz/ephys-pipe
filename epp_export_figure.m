function epp_export_figure(fig, filepath_no_ext, cfg)
%EPP_EXPORT_FIGURE  Save figure via cfg.plot.export_format.

filepath_no_ext = char(filepath_no_ext);
[folder, name] = fileparts(filepath_no_ext);
base = fullfile(folder, name);
formats = cellstr(cfg.plot.export_format);

for k = 1:numel(formats)
    fmt = lower(strtrim(formats{k}));
    out = [base '.' fmt];
    switch fmt
        case 'png'
            drawnow;
            frame = getframe(fig);
            imwrite(frame.cdata, out);
        case 'pdf'
            exportgraphics(fig, out, 'ContentType', 'vector', 'BackgroundColor', 'white');
        otherwise
            error('epp_export_figure:UnknownFormat', 'Unsupported export_format: %s', fmt);
    end
end
end