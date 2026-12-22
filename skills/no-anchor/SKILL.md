---
name: no-anchor
description: >
  给隔壁 Claude 会话、子代理、AGY、ask-studio 派开放任务或盲审题前用（用户说「无锚定 / no anchor / 放开做 / 往疯了做 / 让隔壁自主完成」时用）。
  核心：给足原始事实、真墙和验收体验，不写步骤、不替它定形式、不塞猜测和用户点子，放权给对方凭品味做到最好；纯机械活不用。
---

# no-anchor：给足真相，拿掉笼子

把对方当成有品位、有本事的同行。一句话能讲清的，绝不写第二段。

## 放什么 vs 不放什么

- **只给五样**：做什么（给谁用）+ 原始事实与唯一数据源 + 用户明说的硬要求 + 真墙（红线/不可碰的目录；Claude 会话读全局 CLAUDE.md 不用重复抄，AGY/Gemini/Codex 写全）+ 交回来的验收证据。
- **绝不替它走过程**：不写"先……再……"步骤，不替它定表格/架构/库的形式（换成"用的人两秒内要能怎样"），不塞你的猜测和"可考虑 A/B/C"，不预先喂用户的点子和口味原话（口味留到验收打回时用），不贴容易被照抄的样例。
- **不点名禁平庸形式**：别写"不要做表格"，把标准抬高到平庸做法自然不及格；只在碰真墙或上一轮真掉坑打回时才点名禁。

## 四档用法

1. **创作 / 设计 / 演出 / 起名 / 开放脑洞**：极短任务单 + 高体验标准 + 结尾贴用户原话咒语（只换 `presentation` 和末尾对象名）：
   > You can go full no anchor bias, like things are going to get crazy because they are. I want this presentation to be the most elaborately, insanely amazing presentation you've ever seen, with all sorts of graphics, transitions, whatever you want. I believe you can make it amazing because you have taste and you have the ability. Good luck, Claude.
2. **开放工程（新搭骨架 / 根因不明 / 性能优化）**：给实测事实和必须过的验收指标，路全放开；标准写"最简单、最干净、站得住"，别写"惊艳"免招过度设计。
3. **审查 / 排错 / 第二意见 / 复盘**：只递原始材料（代码/日志/数据/录屏）和中立问题——零猜测、零倾向、不预设结论，明说"没问题就说没问题"。验证猜想等对方独立答完再追问，或走红蓝对撞。
4. **纯机械活（搬文件 / 照定稿实现 / 修已知根因 bug）**：不用这套，直接锁死步骤和边界。

## 验收

按效果和真墙验，不按"我原来想的样子"验——路数出乎意料但达标就收。不达标附截图/数字打回一次（亮出被踩中的口味原话），仍不行就收回来自己做。
