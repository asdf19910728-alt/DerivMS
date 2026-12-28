# ADR-0022 接入

在已集成 integration/mvp-cf 的源码之上，engine.patch 连接路由、规则字段及反应校验，display.patch 更新 UI 说明与试剂目录。保留原文件历史未提交部分，两份补丁只包含本轮源码差异，已用 git apply 在基线副本上回放比对。当前本机已应用，请勿重复应用。后续整合后移除此过渡目录，详见 docs/reviews/GROUPS_2026-12-28.md。
