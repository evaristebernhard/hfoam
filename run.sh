#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=env.sh
source "$SCRIPT_DIR/env.sh"

usage() {
    cat <<'EOF'
用法:
  ./run.sh <neq|eq|stage2|stage3> [算例名] [--test | --end <秒>] [--init]
  ./run.sh exec <算例目录> [--no-mesh]
  ./run.sh fig19 [算例目录]
  ./run.sh -h | --help

子命令说明:
  neq / eq / stage2 / stage3
      从对应模板复制 0/、constant/、system/ 到 runs/<算例名> 并运行计算。
      省略 <算例名> 时自动按 <阶段>-<时间戳> 命名。
  exec <算例目录>
      运行已准备好的算例目录（例如先用 --init 生成并手动改完参数）。
  fig19 [算例目录]
      对指定算例的最新时刻沿 y = 0.1 mm 取样输出 nearWall_Tt.csv。
      不传目录时，复制 runs/reference/stage1/NEQ 的末帧到新目录后取样。

常用选项:
  --test        将 endTime 改为 2.5e-7（推进 0.25 微秒，写出 1 帧）
  --end <秒>    自定义 controlDict 中的 endTime
  --init        只复制模板和改 endTime，不立即运行求解器
  --no-mesh     仅用于 exec，跳过 blockMesh 直接运行求解器

示例:
  ./run.sh neq test-neq --test
  ./run.sh stage2 my-sst --init
  ./run.sh exec runs/my-sst
  ./run.sh fig19
EOF
}

die() {
    echo "错误: $*" >&2
    exit 1
}

read_control_dict_app() {
    local ctrl="$1"
    local app
    app="$(awk '
        /^[[:space:]]*application[[:space:]]+/ {
            sub(/^[[:space:]]*application[[:space:]]+/, "", $0)
            sub(/[[:space:]]*;.*$/, "", $0)
            gsub(/[[:space:]]+/, "", $0)
            print $0
            exit
        }
    ' "$ctrl")"
    [[ -n "$app" ]] || die "无法从 $ctrl 读取 application 字段"
    printf '%s\n' "$app"
}

is_eq_case() {
    local thermo="$1/constant/thermophysicalProperties"
    [[ -f "$thermo" ]] && grep -Eq '^[[:space:]]*downgradeToSingleTemperature[[:space:]]+yes[[:space:]]*;' "$thermo"
}

run_case_dir() {
    local case_dir="$1"
    local no_mesh="${2:-0}"

    [[ -d "$case_dir" ]] || die "算例目录不存在: $case_dir"
    case_dir="$(cd "$case_dir" && pwd)"

    local ctrl="$case_dir/system/controlDict"
    [[ -f "$ctrl" ]] || die "缺少字典文件: $ctrl"

    local solver
    solver="$(read_control_dict_app "$ctrl")"
    command -v "$solver" >/dev/null 2>&1 || die "未找到求解器可执行文件: $solver"

    mkdir -p "$HFOAM/runs"
    touch "$case_dir/case.foam"

    echo "算例目录: $case_dir"
    echo "求解器:   $solver"

    if [[ "$no_mesh" -eq 0 ]]; then
        echo "正在生成网格 (blockMesh)..."
        (cd "$case_dir" && blockMesh > log.blockMesh 2>&1) || {
            echo "blockMesh 失败，末尾日志:" >&2
            tail -n 20 "$case_dir/log.blockMesh" >&2 || true
            exit 1
        }
    fi

    local solver_log="$case_dir/log.$solver"
    echo "正在运行计算 ($solver)..."
    if is_eq_case "$case_dir"; then
        echo "检测到单温 EQ 模式，使用 .openfoam/eq 专用库。"
        (cd "$case_dir" && LD_LIBRARY_PATH="$WM_PROJECT_DIR/eq:$WM_PROJECT_DIR/lib" "$solver" > "$solver_log" 2>&1) || {
            echo "$solver 运行失败，末尾日志:" >&2
            tail -n 25 "$solver_log" >&2 || true
            exit 1
        }
    else
        (cd "$case_dir" && "$solver" > "$solver_log" 2>&1) || {
            echo "$solver 运行失败，末尾日志:" >&2
            tail -n 25 "$solver_log" >&2 || true
            exit 1
        }
    fi

    echo "计算完成，输出目录: $case_dir"
    echo "--- 日志末尾 ($solver_log) ---"
    tail -n 12 "$solver_log"
}

cmd_stage() {
    local target="$1"
    shift

    local template_dir=""
    case "$target" in
        neq)    template_dir="$HFOAM/stage1/NEQ" ;;
        eq)     template_dir="$HFOAM/stage1/EQ" ;;
        stage2) template_dir="$HFOAM/stage2" ;;
        stage3) template_dir="$HFOAM/stage3" ;;
        *)      die "未知阶段: $target" ;;
    esac

    local name=""
    local end_time=""
    local seen_test=0
    local seen_end=0
    local init_only=0

    while [[ $# -gt 0 ]]; do
        case "$1" in
            --test)
                [[ "$seen_end" -eq 0 ]] || die "--test 与 --end 不能同时使用"
                seen_test=1
                end_time="2.5e-7"
                shift
                ;;
            --end)
                [[ "$seen_test" -eq 0 ]] || die "--test 与 --end 不能同时使用"
                [[ $# -ge 2 ]] || die "--end 需要提供时间参数（单位：秒）"
                seen_end=1
                end_time="$2"
                shift 2
                ;;
            --init)
                init_only=1
                shift
                ;;
            -h|--help)
                usage
                exit 0
                ;;
            -*)
                die "未知选项: $1"
                ;;
            *)
                [[ -z "$name" ]] || die "多余的位置参数: $1"
                name="$1"
                shift
                ;;
        esac
    done

    if [[ -z "$name" ]]; then
        name="${target}-$(date +%Y%m%d-%H%M%S)"
    fi

    mkdir -p "$HFOAM/runs"
    local case_dir="$HFOAM/runs/$name"
    [[ ! -e "$case_dir" ]] || die "目标目录已存在，请换一个算例名: $case_dir"

    mkdir -p "$case_dir"
    cp -r "$template_dir/0" "$template_dir/constant" "$template_dir/system" "$case_dir/"
    touch "$case_dir/case.foam"

    if [[ -n "$end_time" ]]; then
        sed -i -E "s|^([[:space:]]*endTime[[:space:]]+)[^;]+;|\1${end_time};|" "$case_dir/system/controlDict"
    fi

    if [[ "$init_only" -eq 1 ]]; then
        echo "已初始化算例目录: $case_dir"
        if [[ -n "$end_time" ]]; then
            echo "已设置 endTime = $end_time"
        fi
        echo "修改字典后可执行: ./run.sh exec runs/$name"
        exit 0
    fi

    run_case_dir "$case_dir" 0
}

cmd_exec() {
    local case_dir=""
    local no_mesh=0

    while [[ $# -gt 0 ]]; do
        case "$1" in
            --no-mesh)
                no_mesh=1
                shift
                ;;
            -h|--help)
                usage
                exit 0
                ;;
            -*)
                die "未知选项: $1"
                ;;
            *)
                [[ -z "$case_dir" ]] || die "多余的位置参数: $1"
                case_dir="$1"
                shift
                ;;
        esac
    done

    [[ -n "$case_dir" ]] || die "exec 需要指定算例目录，例如: ./run.sh exec runs/my-case"
    run_case_dir "$case_dir" "$no_mesh"
}

find_positive_times() {
    local dir="$1"
    find "$dir" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | \
        awk '/^[0-9]+(\.[0-9]+)?([eE][+-]?[0-9]+)?$/ && ($1 + 0) > 0 { print }' | \
        sort -g
}

cmd_fig19() {
    local case_dir=""
    while [[ $# -gt 0 ]]; do
        case "$1" in
            -h|--help)
                usage
                exit 0
                ;;
            -*)
                die "未知选项: $1"
                ;;
            *)
                [[ -z "$case_dir" ]] || die "多余的位置参数: $1"
                case_dir="$1"
                shift
                ;;
        esac
    done

    if [[ -z "$case_dir" ]]; then
        local saved="$HFOAM/runs/reference/stage1/NEQ"
        [[ -d "$saved" ]] || die "未找到参考算例目录: $saved"

        local saved_time
        saved_time="$(find_positive_times "$saved" | tail -n 1)"
        [[ -n "$saved_time" && -f "$saved/$saved_time/Tt" ]] || die "参考目录中未找到有效计算时刻: $saved"

        mkdir -p "$HFOAM/runs"
        case_dir="$HFOAM/runs/fig19-ref-$(date +%Y%m%d-%H%M%S)"
        while [[ -e "$case_dir" ]]; do
            sleep 1
            case_dir="$HFOAM/runs/fig19-ref-$(date +%Y%m%d-%H%M%S)"
        done

        mkdir -p "$case_dir"
        cp -r "$saved/0" "$saved/constant" "$saved/system" "$saved/$saved_time" "$case_dir/"
        echo "已复制参考末帧 ($saved_time s) 到: $case_dir"
    else
        [[ -d "$case_dir" ]] || die "算例目录不存在: $case_dir"
        case_dir="$(cd "$case_dir" && pwd)"
        [[ -d "$case_dir/constant/polyMesh" ]] || die "缺少网格目录 constant/polyMesh: $case_dir"
        local latest_time
        latest_time="$(find_positive_times "$case_dir" | tail -n 1)"
        [[ -n "$latest_time" ]] || die "算例目录中没有正时刻计算结果: $case_dir"
    fi

    echo "正在提取 y = 0.1 mm 近壁温度曲线..."
    (cd "$case_dir" && hy2Foam -postProcess -latestTime -dict "$HFOAM/stage1/sampleFig19" > log.sampleFig19 2>&1) || {
        echo "取样失败，末尾日志:" >&2
        tail -n 20 "$case_dir/log.sampleFig19" >&2 || true
        exit 1
    }

    local csv_path
    csv_path="$(find "$case_dir/postProcessing/Fig19" -name 'nearWall_Tt.csv' | sort | tail -n 1)"
    [[ -n "$csv_path" && -f "$csv_path" ]] || die "未找到生成的 nearWall_Tt.csv"

    echo "CSV 路径: $csv_path"
    echo "总行数 (含表头): $(wc -l < "$csv_path")"
    echo "--- 前 5 行 ---"
    head -n 5 "$csv_path"
}

if [[ $# -eq 0 ]]; then
    usage
    exit 1
fi

subcmd="$1"
shift

case "$subcmd" in
    neq|eq|stage2|stage3) cmd_stage "$subcmd" "$@" ;;
    exec)                 cmd_exec "$@" ;;
    fig19)                cmd_fig19 "$@" ;;
    -h|--help)            usage ;;
    *)                    die "未知子命令: $subcmd（运行 ./run.sh --help 查看帮助）" ;;
esac
