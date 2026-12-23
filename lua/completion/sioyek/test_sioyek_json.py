import importlib.util
from pathlib import Path

# The module name has a dot, so it can't be imported by name.
_spec = importlib.util.spec_from_file_location("sioyek_json", Path(__file__).with_name("sioyek.json.py"))
assert _spec and _spec.loader
sioyek_json = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sioyek_json)


def test_commented_lines_keeps_comment_above_line():
    config = "# Dims white.\ndark_mode_contrast\t0.8\n\n# lost\n\nsearch_url_s\thttps://x?q=\n"
    assert sioyek_json.commented_lines(config) == [
        ("dark_mode_contrast\t0.8", "Dims white."),
        ("search_url_s\thttps://x?q=", ""),
    ]


def test_cpp_value():
    assert sioyek_json.cpp_value("{ 0.97f, 0.5f, 1.0f }") == "0.97 0.5 1.0"
    assert sioyek_json.cpp_value('L"overview_under_cursor"') == "overview_under_cursor"
    assert sioyek_json.cpp_value("true") == "1"


def test_options_reads_type_default_and_range():
    config_cpp = (
        "float DARK_MODE_CONTRAST = 0.8f;\n"
        "bool SUPER_FAST_SEARCH = true;\n"
        'add_float(L"dark_mode_contrast", &DARK_MODE_CONTRAST, FloatExtras{0.0f, 1.0f});\n'
        'add_bool(L"super_fast_search", &SUPER_FAST_SEARCH);\n'
    )
    result = sioyek_json.options(config_cpp)
    assert result["dark_mode_contrast"] == sioyek_json.Option("float", "0.8", "0.0", "1.0")
    assert result["super_fast_search"] == sioyek_json.Option("bool", "1")
    assert result["search_url_z"].type == "string"


def test_commands_registers_aliases_and_any_class_spacing():
    input_cpp = (
        "class  SetFixedVelocityCommand : public Command {\n"
        '    static inline const std::string cname = "set_fixed_velocity";\n'
        '    static inline const std::string hname = "Set velocity";\n'
        "};\n"
        "class CloseWindowCommand : public Command {\n"
        '    static inline const std::string cname = "close_window";\n'
        "};\n"
        "register_command<SetFixedVelocityCommand>();\n"
        'register_command<CloseWindowCommand>("q");\n'
    )
    assert sioyek_json.commands(input_cpp) == {
        "set_fixed_velocity": sioyek_json.Command("Set velocity"),
        "q": sioyek_json.Command("Alias for `close_window`"),
    }


def test_rst_to_markdown_closes_code_block_and_drops_directives():
    rst = "Text :code:`x`.\n\n.. code-block:: console\n\n   x 1\n\n.. _label:\n"
    assert sioyek_json.rst_to_markdown(rst) == "Text `x`.\n\n```\nx 1\n```"


def test_rst_sections_expands_letter_ranges():
    rst = ":code:`search_url_a` to :code:`search_url_z`\n^^^^^^^^^^\n\nURLs.\n"
    assert sioyek_json.rst_sections(rst, {"search_url_a", "search_url_b", "other"}) == {
        "search_url_a": "URLs.",
        "search_url_b": "URLs.",
    }
