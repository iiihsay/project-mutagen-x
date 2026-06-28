import os
import json
import re

PROJECT_DIR = "C:/Users/91799/.gemini/antigravity/scratch/mutation-impact-predictor"

def check_json(file_path):
    print(f"Checking JSON file: {file_path}")
    try:
        with open(file_path, 'r', encoding='utf-8') as f:
            json.load(f)
        print("  -> Valid JSON.")
        return True
    except Exception as e:
        print(f"  -> ERROR in JSON: {e}")
        return False

def check_balanced_brackets(file_path):
    print(f"Checking bracket balancing in: {file_path}")
    try:
        with open(file_path, 'r', encoding='utf-8') as f:
            content = f.read()
        
        stack = []
        brackets = {')': '(', '}': '{', ']': '['}
        lines = content.split('\n')
        
        for line_num, line in enumerate(lines, 1):
            # Ignore comments simple regex
            cleaned_line = re.sub(r'//.*', '', line)
            # Remove string literals to avoid bracket matching inside strings
            cleaned_line = re.sub(r'"[^"\\]*(?:\\.[^"\\]*)*"', '""', cleaned_line)
            cleaned_line = re.sub(r"'[^'\\]*(?:\\.[^'\\]*)*'", "''", cleaned_line)
            cleaned_line = re.sub(r"`[^`\\]*(?:\\.[^`\\]*)*`", "``", cleaned_line)
            
            for char in cleaned_line:
                if char in brackets.values():
                    stack.append((char, line_num))
                elif char in brackets.keys():
                    if not stack:
                        print(f"  -> ERROR: Unmatched closing bracket '{char}' on line {line_num}")
                        return False
                    top_char, top_line = stack.pop()
                    if brackets[char] != top_char:
                        print(f"  -> ERROR: Mismatched bracket '{char}' on line {line_num} (matches '{top_char}' from line {top_line})")
                        return False
        if stack:
            top_char, top_line = stack[-1]
            print(f"  -> ERROR: Unclosed bracket '{top_char}' from line {top_line}")
            return False
            
        print("  -> Brackets are balanced.")
        return True
    except Exception as e:
        print(f"  -> Error reading file: {e}")
        return False

def check_js_imports(js_dir):
    print(f"Checking JS imports in directory: {js_dir}")
    all_ok = True
    for root, _, files in os.walk(js_dir):
        for file in files:
            if file.endswith('.js'):
                file_path = os.path.join(root, file)
                try:
                    with open(file_path, 'r', encoding='utf-8') as f:
                        lines = f.readlines()
                    
                    for line_num, line in enumerate(lines, 1):
                        # Match: import { ... } from './path.js';
                        match = re.search(r'from\s+[\'"](.*?)[\'"]', line)
                        if match:
                            import_path = match.group(1)
                            # Resolve path relative to the file location
                            target_path = os.path.normpath(os.path.join(root, import_path))
                            if not os.path.exists(target_path):
                                print(f"  -> ERROR in {file} (line {line_num}): Imported file '{import_path}' not found at '{target_path}'")
                                all_ok = False
                except Exception as e:
                    print(f"  -> Error checking imports in {file}: {e}")
                    all_ok = False
    if all_ok:
        print("  -> All JS imports are valid.")
    return all_ok

def check_dom_elements():
    print("Checking UI element IDs match index.html...")
    try:
        with open(os.path.join(PROJECT_DIR, "index.html"), 'r', encoding='utf-8') as f:
            html = f.read()
            
        # Find all IDs defined in HTML (e.g. id="someId")
        html_ids = set(re.findall(r'id=["\'](.*?)["\']', html))
        
        # Read ui.js and find all document.getElementById('someId')
        with open(os.path.join(PROJECT_DIR, "js/ui.js"), 'r', encoding='utf-8') as f:
            ui_js = f.read()
            
        js_ids = set(re.findall(r'document\.getElementById\([\'"](.*?)[\'"]\)', ui_js))
        
        missing_ids = js_ids - html_ids
        # Some charts are populated dynamically and might have specific ids
        # Filter out false positives if any, but let's check
        if missing_ids:
            print(f"  -> WARNING: The following IDs are referenced in ui.js but not found in index.html:")
            for m_id in missing_ids:
                print(f"     - {m_id}")
            return False
        else:
            print("  -> All DOM element IDs referenced in ui.js exist in index.html.")
            return True
    except Exception as e:
        print(f"  -> Error reading files: {e}")
        return False

def main():
    print("=== STARTING CODEBASE VERIFICATION ===\n")
    success = True
    
    # 1. Check JSON files
    success &= check_json(os.path.join(PROJECT_DIR, "data/genes.json"))
    success &= check_json(os.path.join(PROJECT_DIR, "data/mutations.json"))
    print()
    
    # 2. Check imports
    success &= check_js_imports(PROJECT_DIR)
    print()
    
    # 3. Check bracket balance
    js_files = ["app.js", "js/ui.js", "js/predictor.js", "js/charts.js", "js/chatbot.js"]
    for js in js_files:
        success &= check_balanced_brackets(os.path.join(PROJECT_DIR, js))
    print()
    
    # 4. Check DOM element mappings
    success &= check_dom_elements()
    print()
    
    if success:
        print("=== VERIFICATION PASSED: CODEBASE IS CLEAN AND WELL-STRUCTURED ===")
    else:
        print("=== VERIFICATION FAILED: PLEASE CORRECT THE ERRORS ABOVE ===")

if __name__ == "__main__":
    main()
