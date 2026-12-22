# 网格转参数化 · Fusion Mesh to Parametric
社区版 v0.6.3 · 维护者：**一块掉色的木头**

为 Autodesk Fusion 把部分结构清楚的 STL 网格重建为可编辑的草图和拉伸特征。能可靠识别时保留原生圆、圆弧和椭圆弧；不是把三角面包进 STEP，也不是任意扫描转实体。需要 Autodesk Fusion，不包含 Autodesk 的软件或 SDK。

## 安装（Mac / Windows）
1. 打开 [v0.6.3 社区版发布页](https://github.com/g294322090-art/fusion-mesh-to-parametric/releases/tag/v0.6.3)，在 Assets（资源）中下载社区版 ZIP 安装包（不是 GitHub 自动生成的 Source code 压缩包），然后解压。保留 `网格转参数化` 文件夹原名；文件夹、主 Python 文件和 manifest 要同名。
2. 在 Fusion 的「设计 → 实用程序 → 附加模块 → 脚本和附加模块」，切到「附加模块」，点「+」选择整个 `网格转参数化` 文件夹，选中并点「运行」。或先把整个文件夹复制到对应系统的 AddIns 目录，再从同一窗口运行：
   - Mac：`~/Library/Application Support/Autodesk/Autodesk Fusion 360/API/AddIns/`
   - Windows：`%APPDATA%\Autodesk\Autodesk Fusion 360\API\AddIns\`
3. 工具栏显示「网格转参数化 0.6.3 测试版」，默认不自启动。若曾装过同插件旧版，停止旧版再运行新版，不同时运行。参照 [Autodesk 安装说明](https://www.autodesk.com/support/technical/article/caas/sfdcarticles/sfdcarticles/How-to-install-an-ADD-IN-and-Script-in-Fusion-360.html)。

## 使用
- **推荐：直接读取原始 STL。** 在启用设计历史的新设计里打开插件，默认「毫米」，点确定后选本地 STL。STL 不记录单位；只有明确知道来源是厘米、米或英寸时才改单位。预览先核对长宽高和识别件数，确认后才生成，不自动修正为自认为正确的尺寸。
- **已在 Fusion 导入：** 选根组件现有网格。无实物参考时保持当前比例；只有已知实物最长边才输入校准值。疑似圆孔或圆角超差时，整组停止，不用一串短直线冒充解析曲线。
- 默认多个原有独立件放在同一结果组件内；打开分件开关只按原来不连通的壳体组织，不做新增切割。直接读文件时，结果组内保留一份参考网格，默认隐藏，可在左侧浏览器点可见性图标显示。不会自动保存、导出、生成刀路或修改文件本身。
- 演示可选 `examples/annulus-and-block-mm.stl`：圆环 + 方块两个独立件，设计单位为毫米，圆环外径 20 mm、孔径 6 mm、厚 4 mm；方块 8 × 8 × 4 mm。示例由随包脚本独立生成，不含实物或客户模型。

## 限制
- 仅标准二进制或文本 STL，最多 4 万三角面；不支持 OBJ、3MF、任意自由曲面、斜轴摆放或所有非流形网格。不补洞，不做面片兜底，也不保证全参数约束或原设计特征历史。
- 节点偏差是对离散网格的估计或抽样，不能当作整面误差上限或加工公差。实际制作前核对基准尺寸、孔和配合。
- 单一实测样本曾在 Mac 自动重建 20/20 件；不代表其他模型有相同通过率。Windows 同一 0.6.3 安装包发布文件已校验，不能据此宣称做过等价的 Windows 几何验收。
- 插件目录中的原始「README-先看.md」随已验收包原样保留，其中 Mac-only 指当时的测试阶段；以本仓库说明为准。

## English summary
This unofficial Autodesk Fusion add-in reconstructs supported STL meshes into editable sketches and extrusion features. Direct STL mode interprets coordinates as millimetres by default; STL itself carries no units. Review preview dimensions before creating features. Unsupported or ambiguous curvature may be rejected. Autodesk software is not bundled.

## 作者与联系方式 / Author & Contact

**一块掉色的木头** · 木工 CNC｜CAD/CAM｜AI 自动化｜开源工具开发。

- 抖音（Douyin）：搜索「一块掉色的木头｜LifeOS开发日志」，或打开[数控加工相关作品](https://www.douyin.com/video/7710869264210973864)，点击作者头像进入主页。
- GitHub：[g294322090-art](https://github.com/g294322090-art)
- 插件使用问题、功能建议和缺陷反馈：[GitHub Issues](https://github.com/g294322090-art/fusion-mesh-to-parametric/issues)。

## 许可
GitHub 主仓库已公开发布 [v0.6.3 社区版](https://github.com/g294322090-art/fusion-mesh-to-parametric/releases/tag/v0.6.3)，Gitee 镜像尚未发布。仓库名 `fusion-mesh-to-parametric`，维护者署名「一块掉色的木头」。插件目录与经测试的 0.6.3 仅有 manifest 作者显示名一处差异，不改变加载标识或执行逻辑。见 [LICENSE](LICENSE) 与 [NOTICE.md](NOTICE.md)。
