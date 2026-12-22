function quoted = hbi_shell_quote(value)
%HBI_SHELL_QUOTE Quote a single path argument for the POSIX shell.
% Close the single-quoted string for each embedded apostrophe, then reopen.
q = char(39);
quoted = [q strrep(char(value), q, [q '"' q '"' q]) q];
end
